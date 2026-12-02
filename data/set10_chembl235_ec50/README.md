# set10_chembl235_ec50

Real published data: curated ChEMBL activity for target CHEMBL235 (EC50, nM), taken
from the MIT-licensed MoleculeACE benchmark file `CHEMBL235_EC50.csv` (molML/MoleculeACE).
24 compounds of one congeneric series, 2800..16000 nM.
Built by `tools/build_real_sets.py`; values and structures are copied as published.
`clean/` presents them plainly, `messy/` in patent-table style (mixed codes, decimal comma,
a qualifier row, an ND row). `activity_reference.csv` is the gold file and is not fed to the tool.
