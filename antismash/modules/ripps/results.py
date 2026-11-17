# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Results for RiPP precursor peptide prediction """

from dataclasses import dataclass

from antismash.common.module_results import ModuleResults
from antismash.modules.ripps.types import RiPPType


@dataclass(frozen=True)
class Core:
    """ A predicted precursor peptide core with predicted properties of its mature product.


    Attributes:
        start: The start position of the core in the precursor peptide sequence.
        end: The end position of the core in the precursor peptide sequence.
        sequence: The amino acid sequence of the core.
    """
    start: int
    end: int
    sequence: str
    type: RiPPType


class RiPPResults(ModuleResults):
    """ Results for RiPP precursor peptide prediction """
    schema_version = 1

    def __init__(self, record_id: str, precursors: list) -> None:
        super().__init__(record_id)
