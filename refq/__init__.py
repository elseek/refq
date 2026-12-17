"""refq — how far a DockQ verdict moves when the reference structure is exchanged.

    from refq import crossing, estimate, estimate_predicted, query
    query(0.48, table="antibody")                 # class table, experimental structures
    estimate(0.78, "xray", 2.0, rfree=0.24)       # interval for an experimental structure and its reference
    estimate_predicted(0.78)                      # interval for a predicted structure
    crossing(0.60)                                # how often the verdict at a threshold changes
    read_reference("4nc0.cif.gz")                 # method, resolution and Rfree of a reference, from its mmCIF file
    change_probability(0.83, 0.80)                # probability that the verdict of a prediction at a threshold changes
    compare(rows, group="entry")                  # success rates of several methods and their differences on a benchmark
    compare(rows, group="entry", table="general") # the same for protein-protein interfaces that contain no antibody
"""
__version__ = "0.5.0"

from .core import TableError, load_table, query  # noqa: E402
from .percase import estimate, load_model  # noqa: E402
from .predicted import estimate_predicted, load_predicted  # noqa: E402
from .reference import ReferenceFileError, read_reference  # noqa: E402
from .shifts import change_probability, load_shifts  # noqa: E402
from .benchmark import compare  # noqa: E402
from .threshold import crossing, load_threshold  # noqa: E402

__all__ = ["estimate", "estimate_predicted", "crossing", "query", "read_reference", "change_probability", "compare",
           "load_model", "load_predicted", "load_threshold", "load_shifts", "load_table", "TableError", "ReferenceFileError"]
