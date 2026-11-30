# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" The building blocks for defining a RiPP type. """

from __future__ import annotations

import re
from collections.abc import Callable, Collection
from dataclasses import dataclass, field
from enum import Flag, StrEnum, auto
from pathlib import Path
from typing import Any, assert_never

from antismash.common.hmmer import ensure_database_pressed
from antismash.common.secmet import CDSFeature

from ..chemistry import AMINO_ACIDS
from ._product import ProductModel


def get_data_path(*parts: Path | str) -> Path:
    """ Returns the path to the data directory for the RiPPs module """
    return Path(__file__).parent.parent / "data" / Path(*parts)


class HMMEngine(StrEnum):
    """ The HMM engine to use for profile searches """
    HMMER2 = auto()
    HMMER3 = auto()


def get_hmm_engine(profile: Path) -> HMMEngine:
    """ Returns the HMM engine to use for a profile """
    with profile.open("r", encoding="utf-8") as handle:
        header = handle.readline()
    return HMMEngine(header[:6].lower())


@dataclass(frozen=True)
class AnchorInfo:
    """ Information about the anchor CDSFeature """
    feature: CDSFeature
    distance: int

    def __post_init__(self) -> None:
        if self.distance < 0:
            raise ValueError("anchor distance cannot be negative")

    def __lt__(self, other: Any) -> bool:
        if other is None:
            return True
        if not isinstance(other, AnchorInfo):
            raise TypeError(f"Cannot compare AnchorInfo to {type(other)}")
        return self.distance < other.distance


@dataclass(frozen=True, kw_only=True)
class CandidateValidation:
    """ Helper data structure for CandidateConstraints.is_valid_candidate. """
    valid: bool
    anchor_info: AnchorInfo | None = None

    def __bool__(self) -> bool:
        return self.valid


@dataclass(frozen=True)
class CandidateConstraints:
    """ Constraints on the properties of a candidate precursor peptide for a RiPP type.

    Attributes:
        min_length: The minimum length of a candidate precursor peptide.
        max_length: The maximum length of a candidate precursor peptide.
        anchor_domains: Profile names of the core enzyme domains that a candidate
                        must be in proximity to in order to be considered a candidate.
        max_distance_to_anchor: The maximum distance a candidate can be from an anchor domain.
    """
    min_length: int
    max_length: int
    anchor_domains: frozenset[str] = frozenset()
    max_distance_to_anchor: int = 10_000

    def is_valid_candidate(
        self,
        cds: CDSFeature,
        anchors: Collection[CDSFeature],
        distance_callback: Callable[[CDSFeature, CDSFeature], int],
    ) -> CandidateValidation:
        """ Check if a candidate CDS fulfills all of the constraints. """
        if not self.min_length <= len(cds.translation) <= self.max_length:
            return CandidateValidation(valid=False)

        if not self.anchor_domains:
            return CandidateValidation(valid=True)

        if not anchors:
            return CandidateValidation(valid=False)

        info = find_closest_anchor(cds, anchors, distance_callback)
        if info.distance > self.max_distance_to_anchor:
            return CandidateValidation(valid=False)

        return CandidateValidation(valid=True, anchor_info=info)


    def validate(self) -> list[str]:
        """ Validates the candidate constraints and returns a list of errors. """
        errors: list[str] = []
        if self.min_length < 1:
            errors.append(f"min_length must be >= 1, got {self.min_length}")
        if self.max_length < self.min_length:
            errors.append(
                f"max_length ({self.max_length}) must be >= min_length ({self.min_length})"
            )
        if self.max_distance_to_anchor < 0:
            errors.append(
                f"max_distance_to_anchor must be >= 0, got {self.max_distance_to_anchor}"
            )
        return errors


def find_closest_anchor(
    cds: CDSFeature,
    anchors: Collection[CDSFeature],
    distance_callback: Callable[[CDSFeature, CDSFeature], int]
) -> AnchorInfo:
    """ Find the closest anchor CDS to a given CDS.

    Arguments:
        cds: The CDS feature to find the closest anchor to.
        anchors: An iterable of anchor CDS features.
    Returns:
        The closest anchor CDS feature and the distance to it.
    """
    if not anchors:
        raise ValueError("No anchors provided!")

    anchor_distances = (AnchorInfo(a, distance_callback(cds, a)) for a in anchors)
    return min(anchor_distances)


@dataclass(frozen=True)
class Requirement:
    """ The base class for a requirement for a candidate precursor peptide for a RiPP type.

    Attributes:
        id: The unique identifier for the requirement.
        generic: Whether the requirement is a generic requirement that can found in multiple
                 RiPP types, so can't be used to tell types apart.
    """
    id: str
    generic: bool = field(default=False, kw_only=True)

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:  # pylint: disable=unused-argument
        """ Prepares any data needed for the requirement and returns a list of warnings. """
        return []

    def validate(self) -> list[str]:
        """ Validates the requirement and returns a list of errors. """
        errors: list[str] = []
        if re.fullmatch(r"[a-z][a-z0-9-]*", self.id) is None:
            errors.append(f"id must be lowercase alphanumeric with dashes, got {self.id}")
        return errors


@dataclass(frozen=True)
class ProfileRequirement(Requirement):
    """ A requirement for a profile to be present in a candidate precursor peptide for a RiPP type.

    Attributes:
        profile: The path to the profile.
        threshold: The minimum bitscore for a hit to count.
        weight: The multiplier for the bitscore when scoring.
    """
    profile: Path
    threshold: float
    weight: float = 1.0

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:
        """ Make sure the profile exists and is pressed. """
        errors: list[str] = []
        try:
            # only hmmer3 models need pressing
            if get_hmm_engine(self.profile) == HMMEngine.HMMER3:
                errors += ensure_database_pressed(str(self.profile), return_not_raise=logging_only)
        except (OSError, ValueError) as err:
            errors.append(f"failed to read profile {self.profile}: {err}")
            if not logging_only:
                raise
        return errors

    def validate(self) -> list[str]:
        errors = super().validate()

        if not (self.profile.exists() and self.profile.is_file()):
            errors.append(f"profile {self.profile} does not exist or is no file")
            return errors

        try:
            engine = get_hmm_engine(self.profile)
        except (OSError, ValueError) as err:
            errors.append(f"failed to read profile {self.profile}: {err}")
            return errors

        if engine == HMMEngine.HMMER3 and self.threshold < 0:
            errors.append(f"threshold must be >= 0 for HMMER3 profiles, got {self.threshold}")

        return errors

    def validate_scoring(self) -> list[str]:
        """ Validates the scoring parameters and returns a list of errors. """
        errors = []
        if self.weight <= 0:
            errors.append(f"weight must be > 0, got {self.weight}")

        return errors


class RegexMatchRegion(StrEnum):
    """ The region of a candidate precursor peptide to search for a regex match. """
    FULL = auto()
    N_TERMINAL = auto()
    C_TERMINAL = auto()


@dataclass(frozen=True)
class RegexRequirement(Requirement):
    """ A requirement for a regular expression match.

    Attributes:
        pattern: The regular expression pattern to match.
        score: The score given for a regex hit, can be 0 if the regex is used for
               cleavage site detection rather than scoring.
        region: The region of the candidate precursor peptide to search for a match.
    """
    pattern: str
    score: float = 0.0
    region: RegexMatchRegion = RegexMatchRegion.FULL

    def validate(self) -> list[str]:
        errors = super().validate()
        try:
            # this used to be a public function in 3.10, but is now private...
            min_width, _ = re._parser.parse(self.pattern).getwidth()  # type: ignore[attr-defined]  # pylint: disable=protected-access
        except re.error as err:
            errors.append(f"invalid regex pattern {self.pattern}: {err}")
        else:
            if min_width == 0:
                errors.append(f"regex pattern {self.pattern} can match an empty sequence")

        return errors

    def validate_scoring(self) -> list[str]:
        """ Validates the scoring parameters and returns a list of errors. *"""
        errors = []
        if self.score <= 0:
            errors.append(f"score must be > 0, got {self.score}")

        return errors


@dataclass(frozen=True)
class DomainRequirement(Requirement):
    """ A requirement for domains to be present in a candidate precursor peptide for a RiPP type.

    Attributes:
        domains: The names of the required domains.
        score: The score given for a domain hit.
    """
    domains: frozenset[str]
    score: float

    def validate(self) -> list[str]:
        errors = super().validate()
        if not self.domains:
            errors.append("domains must be non-empty")
        return errors

    def validate_scoring(self) -> list[str]:
        """ Validates the scoring parameters and returns a list of errors. """
        errors = []
        if self.score <= 0:
            errors.append(f"score must be > 0, got {self.score}")

        return errors


AnyRequirement = ProfileRequirement | RegexRequirement | DomainRequirement
PositionalRequirement = ProfileRequirement | RegexRequirement


class CleavageAnchor(StrEnum):
    """ Which end of the requirements match the cleavage site is relative to."""
    START = auto()
    END = auto()


@dataclass(frozen=True)
class CleavageRule:
    """ Rule for locating cleavage sites from a requirements match in candidate precursor peptides

    For rules covering tail cleavage, "remaining" refers to the number of amino acids in the tail,
    not the core.

    Attributes:
        requirement: The requirement that must be met for the cleavage rule to apply.
        anchor: Is the cleavage site at the start or end of the requirement match.
        offset: The offset from the anchor point to the cleavage site.
        min_remaining: The minimum number of amino acids that must remain after the cleavage site.
        max_remaining: The maximum number of amino acids that can remain after the cleavage site,
                       or None if there is no limit.
    """
    requirement: PositionalRequirement
    anchor: CleavageAnchor = CleavageAnchor.END
    offset: int = 0
    min_remaining: int = 0
    max_remaining: int | None = None

    def allows_cleavage(self, site: int, length: int) -> bool:
        """ Check if the rule allows a cleavage site a the given position.

        Arguments:
            site: The index of the first residue after the cleavage.
            length: The length of the full precursor peptide sequence.
        """
        remaining = length - site
        if remaining < self.min_remaining:
            return False
        return self.max_remaining is None or remaining <= self.max_remaining

    def validate(self) -> list[str]:
        """ Validates the cleavage rule and returns a list of errors. """
        errors: list[str] = []
        if self.min_remaining < 0:
            errors.append(f"min_remaining must be >= 0, got {self.min_remaining}")
        if self.max_remaining is not None and self.max_remaining < max(1, self.min_remaining):
            errors.append(
                f"max_remaining must be >= {max(1, self.min_remaining)}, "
                f"got {self.max_remaining}"
            )
        return errors


@dataclass(frozen=True)
class LengthFallback:
    """ A best guess fallback for the leader peptide length when no cleavage site can be found.

    Attributes:
        fraction: The fraction of the precursor peptide length to use as the leader length.
        offset: An offset to add to the core length after applying the fraction.
    """
    fraction: float
    offset: int = 0

    def get_site_idx(self, length: int) -> int:
        """ Returns the index of the first residue after the cleavage site. """
        leader_length = int(length * self.fraction) + self.offset
        return max(1, min(length - 1, leader_length))

    def validate(self) -> list[str]:
        """ Validates the length fallback and returns a list of errors. """
        errors: list[str] = []
        if not 0 <= self.fraction <= 1:
            errors.append(f"fraction must be between 0 and 1, got {self.fraction}")
        return errors


@dataclass(frozen=True)
class SnapToMotif:
    """ Adjust start of the core to a conserved motif if that leaves enough amino acids in the core

    Attributes:
        requirement: The requirement that must be met for the snap to motif rule to apply.
        min_remaining: The minimum number of amino acids that must remain after the snap to motif.
        max_remaining: The maximum number of amino acids that can remain after the snap to motif.
    """
    requirement: PositionalRequirement
    min_remaining: int
    max_remaining: int

    def validate(self) -> list[str]:
        """ Validates the snap to motif rule and returns a list of errors. """
        errors: list[str] = []
        if self.min_remaining <= 0:
            errors.append(f"min_remaining must be >= 1, got {self.min_remaining}")
        if self.max_remaining < 0:
            errors.append(f"max_remaining must be >= 0, got {self.max_remaining}")
        if self.min_remaining > self.max_remaining:
            errors.append(
                f"min_remaining ({self.min_remaining}) must be "
                f"<= max_remaining ({self.max_remaining})"
            )
        return errors


@dataclass(frozen=True, kw_only=True)
class LeaderTail:
    """ Rules on how to find the leader and tail regions of a precursor peptide.

    At least one leader or fallback rule must be provided.
    So far, all "leaderless" RiPPs at least have a starting Methionine that gets cleaved off.

    Attributes:
        leader: A tuple of cleavage rules for the leader region.
        tail: A tuple of cleavage rules for the tail region.
        fallback: A fallback for the core length if no cleavage site can be found.
        snap: A rule for snapping the start of the core to a conserved motif.
    """
    leader: tuple[CleavageRule, ...] = ()
    tail: tuple[CleavageRule, ...] = ()
    fallback: LengthFallback | None = None
    snap: SnapToMotif | None = None

    def validate(self) -> list[str]:
        """ Validates the leader and tail rules and returns a list of errors. """
        errors: list[str] = []
        if not self.leader and self.fallback is None:
            errors.append("At least one leader rule or a fallback must be provided.")
        for rule in self.leader:
            errors.extend(_prefixed(f"leader rule {rule.requirement.id}", rule.validate()))
        for rule in self.tail:
            errors.extend(_prefixed(f"tail rule {rule.requirement.id}", rule.validate()))
        if self.fallback is not None:
            errors.extend(self.fallback.validate())
        if self.snap is not None:
            errors.extend(self.snap.validate())

        return errors


@dataclass(frozen=True)
class MultiCore:
    """ Handle precursor peptides with multiple cores.

    Examples include cyanobactins and fungal RiPPs.

    Attributes:
        start: The requirement that must be met for the start of a core.
        end: The requirement that must be met for the end of a core.
        min_length: The minimum length of a core.
        max_length: The maximum length of a core.
    """
    start: PositionalRequirement
    end: PositionalRequirement
    min_length: int
    max_length: int

    def validate(self) -> list[str]:
        """ Validates the multi-core rules and returns a list of errors. """
        errors: list[str] = []
        if self.min_length < 1:
            errors.append(f"min_length must be >= 1, got {self.min_length}")
        if self.max_length < self.min_length:
            errors.append(
                f"max_length ({self.max_length}) must be >= min_length ({self.min_length})")
        return errors


@dataclass(frozen=True)
class NoCore:
    """ Mark that no core detection rule exists for this RiPP type"""

    def validate(self) -> list[str]:
        """ Validates the no-core rule and returns a list of errors. """
        return []


# collect all the core detection rules into a single type for type checking
CoreFinder = LeaderTail | MultiCore | NoCore


@dataclass(frozen=True, kw_only=True)
class ContextScoring:  # pylint: disable=too-many-instance-attributes  # sod off, pylint
    """ Rules for setting distances between the core and anchor domains and associated scores.

    Attributes:
        far_distance: The distance in base pairs for a "far" anchor domain.
        near_distance: The distance in base pairs for a "near" anchor domain.
        adjacent_distance: The distance in base pairs for an "adjacent" anchor domain.
        far_score: The score for a "far" anchor domain.
        near_score: The score for a "near" anchor domain.
        adjacent_score: The score for an "adjacent" anchor domain.
        same_strand_score: The score for an anchor domain on the same strand as the core.
        alternative_start_score: The score for a core peptide using an alternative start codon
    """
    # Distances in base pairs
    far_distance: int = 1000
    near_distance: int = 500
    adjacent_distance: int = 150

    # scores
    far_score: float = -2.0
    near_score: float = 1.0
    adjacent_score: float = 1.0
    same_strand_score: float = 0.0
    alternative_start_score: float = 0.0

    def validate(self) -> list[str]:
        """ Validates the context scoring rules and returns a list of errors. """
        errors: list[str] = []
        if self.far_distance < 0:
            errors.append(f"far_distance must be >= 0, got {self.far_distance}")
        if self.near_distance < 0:
            errors.append(f"near_distance must be >= 0, got {self.near_distance}")
        if self.adjacent_distance < 0:
            errors.append(f"adjacent_distance must be >= 0, got {self.adjacent_distance}")
        if self.far_distance < self.near_distance:
            errors.append(
                f"far_distance ({self.far_distance}) must be >= "
                f"near_distance ({self.near_distance})"
            )
        if self.near_distance < self.adjacent_distance:
            errors.append(
                f"near_distance ({self.near_distance}) must be >= "
                f"adjacent_distance ({self.adjacent_distance})"
            )
        return errors


class DisplayAlternatives(Flag):
    """ Flags for different display options for alternative cores in the RiPP output. """
    NONE = 0
    DEHYDRATIONS = auto()
    METHYLATIONS = auto()


@dataclass(frozen=True, kw_only=True)
class DisplayModifier:
    """ Modifiers for changes in the RiPP output"""
    colour_subset: frozenset[str] = frozenset()
    alternative_cores: DisplayAlternatives = DisplayAlternatives.NONE

    def validate(self) -> list[str]:
        """Validates the display modifiers and returns a list of errors"""
        errors: list[str] = []
        if self.colour_subset and not self.colour_subset.issubset(AMINO_ACIDS):
            errors.append(
                f"colour_subset must be a subset of {AMINO_ACIDS}, got {self.colour_subset}"
            )

        return errors


@dataclass(frozen=True, kw_only=True)
class RiPPType:  # pylint: disable=too-many-instance-attributes  # sod off, pylint
    """ The base class for all RiPP types"""
    name: str
    description: str
    constraints: CandidateConstraints
    requirements: tuple[AnyRequirement, ...]
    threshold: float
    products: frozenset[str]

    model: ProductModel = ProductModel()
    core: CoreFinder = NoCore()
    context: ContextScoring | None = None
    display: DisplayModifier = DisplayModifier()

    def get_all_requirements(self) -> list[AnyRequirement]:
        """ Get all requirements for the RiPP type, including those in the core finder. """
        requirements: list[AnyRequirement] = list(self.requirements)
        match self.core:
            case LeaderTail():
                requirements.extend(rule.requirement for rule in self.core.leader)
                requirements.extend(rule.requirement for rule in self.core.tail)
                requirements.extend([self.core.snap.requirement] if self.core.snap else [])
            case MultiCore():
                requirements.append(self.core.start)
                requirements.append(self.core.end)
            case NoCore():
                pass
            case _:
                assert_never(self.core)
        ret: list[AnyRequirement] = []
        for req in requirements:
            if req not in ret:
                ret.append(req)
        return ret

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:
        """ Prepare the data for the RiPP type, return a list of errors. """
        errors: list[str] = []
        for requirement in self.get_all_requirements():
            errors.extend(_prefixed(f"requirement: {requirement.id}",
                requirement.prepare_data(logging_only=logging_only)))

        return errors

    def validate(self) -> list[str]:
        """ Validates the RiPP type and returns a list of errors. """
        errors: list[str] = []
        if not re.fullmatch(r"[a-z][a-z0-9-]*", self.name):
            errors.append("name must be lowercase alphanumeric with dashes")
        if not self.description:
            errors.append("description must be non-empty")
        if self.threshold <= 0:
            errors.append(f"threshold must be > 0, got {self.threshold}")

        errors.extend(_prefixed("constraints", self.constraints.validate()))
        if not self.products:
            errors.append("at least one product must be provided")

        if not self.requirements:
            errors.append("at least one requirement must be provided")

        specific_requirement_found = False
        for requirement in self.requirements:
            errors.extend(_prefixed(f"requirement: {requirement.id}",
                requirement.validate_scoring()))
            if not requirement.generic:
                specific_requirement_found = True
        if not specific_requirement_found:
            errors.append("at least one specific requirement must be provided")

        errors.extend(_prefixed("core", self.core.validate()))

        requirements = self.get_all_requirements()
        requirement_by_id: dict[str, Requirement] = {}
        for requirement in requirements:
            errors.extend(_prefixed(f"requirement: {requirement.id}",
                requirement.validate()))
            if requirement.id in requirement_by_id and \
                    requirement_by_id[requirement.id] is not requirement:
                errors.append(
                    f"requirement {requirement.id} is not unique, "
                    f"already used by {requirement_by_id[requirement.id]}"
                )
                continue

            requirement_by_id[requirement.id] = requirement

        if self.context is not None:
            errors.extend(_prefixed("context", self.context.validate()))
            if not self.constraints.anchor_domains:
                errors.append("context scoring requires at least one anchor domain")

        errors.extend(_prefixed("display", self.display.validate()))

        return errors


def _prefixed(prefix: str, errors: list[str]) -> list[str]:
    """ Prefixes each error message with the given prefix. """
    return [f"{prefix}: {error}" for error in errors]
