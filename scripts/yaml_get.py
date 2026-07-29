#!/usr/bin/env python3
import sys, yaml
from pathlib import Path
if len(sys.argv)!=3: raise SystemExit('usage: yaml_get.py CONFIG key.subkey')
data=yaml.safe_load(Path(sys.argv[1]).read_text()) or {}
value=data
for part in sys.argv[2].split('.'):
    value=value[part]
if isinstance(value,bool): print('true' if value else 'false')
elif value is None: print('')
else: print(value)
