import chemicals, pandas as pd
from chemicals import reaction, electrochem, identifiers
print("chemicals", chemicals.__version__)
print([n for n in dir(reaction) if not n.startswith('_')][:80])
print([n for n in dir(electrochem) if 'aq' in n.lower() or 'CRC' in n or 'thermo' in n.lower()])
