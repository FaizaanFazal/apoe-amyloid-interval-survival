"""Quote relocated conda R launcher assignments when a project path has spaces.

Run with the project .venv interpreter after restoring the local R binary runtime.
Only changes generated runtime launchers; never accesses Clinical/.
"""
from pathlib import Path
import re
import sys

root=Path(__file__).resolve().parents[1]
assert Path(sys.prefix).resolve()==(root/'.venv').resolve()
p=root/'.r-runtime/lib/R/bin/R'
s=p.read_text()
s=re.sub(r'^(R_HOME_DIR|R_SHARE_DIR|R_INCLUDE_DIR|R_DOC_DIR)=([^"\n].*)$',
         lambda m: m[1]+'="'+m[2]+'"',s,flags=re.M)
s=re.sub(r'^SED=.*$', 'SED=/usr/bin/sed',s,flags=re.M)
p.write_text(s)
print('Local R launcher path assignments quoted.')
