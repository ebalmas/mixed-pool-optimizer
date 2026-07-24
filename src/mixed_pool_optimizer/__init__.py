"""mixed_pool_optimizer

Tools to design balanced mixed-chemistry Illumina index pools (10x Genomics,
PIPseq, Parse Biosciences WT/EC) with support for:

- Fixing specific indexes per library type so they are always included.
- Assigning sequencing-depth ratios ("weights") to individual libraries or to
  whole library types, so the base-balance scoring reflects how deeply each
  library will actually be sequenced (e.g. 1 GEX : 1/12 feature-barcode).

See README.md for full documentation.
"""

from .version import __version__

__all__ = ["__version__"]
