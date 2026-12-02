# set04_chembl204_ki

Real published data: curated ChEMBL activity for target CHEMBL204 (Ki, nM), taken
from the MIT-licensed MoleculeACE benchmark file `CHEMBL204_Ki.csv` (molML/MoleculeACE).
24 compounds of one congeneric series, 0.16..123 nM.
Built by `tools/build_real_sets.py`; values and structures are copied as published.
`clean/` presents them plainly, `messy/` in patent-table style (mixed codes, decimal comma,
a qualifier row, an ND row). `activity_reference.csv` is the gold file and is not fed to the tool.
