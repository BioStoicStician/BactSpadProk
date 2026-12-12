"""BactSpadProk: Automated batch prokaryotic genome assembly (SPAdes) and annotation (Prokka)."""

from bactspadprok.make_class import Make_Class
from bactspadprok.prokka_annotator_class import Prokka_Annotator_Class
from bactspadprok.spades_assembler import Spades_Assembler_Class

__all__ = [
    "Spades_Assembler_Class",
    "Prokka_Annotator_Class",
    "Make_Class",
]

__version__ = "1.0.0"
