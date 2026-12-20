"""
CAS 590 package for studying how rocket launches may change the upper atmosphere.

What this research asks:
- How do different rocket fuels and launch rates change emissions?
- How do those emissions affect temperature, black carbon, and ozone?
- Does the atmosphere respond in a simple linear way as launches scale up?

Modules:
- `io`: load data from Google Drive Cloud or remote servers
- `preprocessing`: convert coordinates and units so datasets can be compared
- `emissions`: turn launch records into fuel-specific emission totals
- `scenarios`: build "what if" launch futures (Stage I of the process model)
- `comparisons`: Stage II response anomalies, linearity tests, and Maloney bridge
- `visualization`: make research figures for notebooks and reports

Commenting style (see `.cursor/rules/commenting-hygiene.mdc`):
plain-English concept notes plus `# Lexicon:` keyword footers on non-trivial functions.
"""

__version__ = "0.1.0"

from . import io
from . import preprocessing
from . import emissions
from . import scenarios
from . import comparisons
from . import visualization

__all__ = [
    "io",
    "preprocessing",
    "emissions",
    "scenarios",
    "comparisons",
    "visualization",
    "__version__",
]
