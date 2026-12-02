# set08_chembl231_ki

Real published data: curated ChEMBL activity for target CHEMBL231 (Ki, nM), taken
from the MIT-licensed MoleculeACE benchmark file `CHEMBL231_Ki.csv` (molML/MoleculeACE).
24 compounds of one congeneric series, 15.85..125.89 nM.
Built by `tools/build_real_sets.py`; values and structures are copied as published.
`clean/` presents them plainly, `messy/` in patent-table style (mixed codes, decimal comma,
a qualifier row, an ND row). `activity_reference.csv` is the gold file and is not fed to the tool.
