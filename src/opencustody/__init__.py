"""opencustody - open-source custody-transfer calculations for liquid hydrocarbons.

Subpackages
-----------
liquids      CTL/CPL volume corrections, base density, ticket quantities.
proving      Meter proving with pipe and small-volume provers.
uncertainty  GUM and Monte Carlo uncertainty budgets with ready-made templates.

Results are only as good as the inputs and the rounding profile chosen.
Validate against the published examples of the standards your contracts cite
before using any result for custody transfer.
"""

__version__ = "0.1.0"

from .liquids import compute_ctpl, compute_ctpl_15c, compute_ctpl_api, dynamic_ticket  # noqa: E402
from .proving import Prover, ProvingRun, prove_meter  # noqa: E402

__all__ = [
    "__version__", "compute_ctpl", "compute_ctpl_15c", "compute_ctpl_api",
    "dynamic_ticket", "Prover", "ProvingRun", "prove_meter",
]
