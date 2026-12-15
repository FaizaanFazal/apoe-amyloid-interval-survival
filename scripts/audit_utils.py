"""Reusable, read-only audit helpers. Analysis choices live in notebooks."""
from pathlib import Path
import hashlib
import json
import shutil
import zipfile
import xml.etree.ElementTree as ET
import pandas as pd
import numpy as np


def rscript(root):
    """Prefer the original local R runtime and otherwise use Rscript on PATH."""
    local = Path(root) / ".r-runtime" / "bin" / "Rscript"
    if local.is_file():
        return local
    executable = shutil.which("Rscript")
    if executable is None:
        raise FileNotFoundError("Rscript is required. Install R and add Rscript to PATH.")
    return Path(executable)

def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def clinical_fingerprints(root):
    return {str(p.relative_to(root)): sha256(p) for p in sorted((root/'Clinical').rglob('*')) if p.is_file()}

def source(root, pattern):
    paths = sorted(p for p in (root/'Clinical').rglob(pattern) if 'oasis_datta' not in p.parts)
    if len(paths) != 1:
        raise ValueError(f'Expected one canonical {pattern}; found {len(paths)}')
    return paths[0]

def genotype_dose(values):
    s = values.astype(str).str.strip().str.replace(r'\.0$', '', regex=True).str.replace('/', '', regex=False)
    return s.str.count('4').where(s.isin(['22','23','24','33','34','44']))

def audit_spine(visits, genotypes, baseline_value, event_threshold):
    """Temporary baseline eligibility summary, not a final analysis dataset.

    Input columns: sid, time, value; genotypes indexed by sid. Requires valid times
    and values. Stable sort; later events must occur strictly after baseline.
    """
    v = visits.sort_values(['sid','time'], kind='stable')
    first = v.groupby('sid', sort=True).first()[['time','value']].rename(columns={'time':'baseline','value':'baseline_value'})
    c = first.join(genotypes.rename('dose'))
    c = c.loc[c.baseline_value.eq(baseline_value) & c.dose.notna()].copy()
    c['visits'] = v.groupby('sid').size()
    c['distinct_times'] = v.groupby('sid').time.nunique()
    c['last'] = v.groupby('sid').time.max()
    x = v.join(c[['baseline']], on='sid')
    events = x.loc[x.value.ge(event_threshold) & x.time.gt(x.baseline)]
    c['event_time'] = events.groupby('sid').time.min()
    c['event'] = c.event_time.notna()
    return c

def closest_measurement(c, measurements, lower, upper, pre_event=True):
    """Select closest to clinical baseline; ties prefer earlier date then source order."""
    m = measurements.join(c[['baseline','last','event_time','event','dose']],on='sid',how='inner').copy()
    delta = m.time - m.baseline
    m['offset_days'] = delta.dt.days if pd.api.types.is_timedelta64_dtype(delta) else delta
    m = m.loc[m.offset_days.between(lower,upper)]
    if pre_event:
        m = m.loc[m.event_time.isna() | m.time.lt(m.event_time)]
    m['distance'] = m.offset_days.abs()
    return m.sort_values(['sid','distance','time'],kind='stable').drop_duplicates('sid').set_index('sid')

def group_counts(c, name):
    out = c.groupby('dose',dropna=False).agg(subjects=('event','size'),events=('event','sum')).reset_index()
    out.insert(0,'definition',name)
    return out

def timing_bins(m):
    x = m.offset_days
    labels = ['before baseline (<0)','same day (0)','1–90 days after','91–180 days after','181–365 days after']
    counts = [x.lt(0).sum(),x.eq(0).sum(),x.between(1,90).sum(),x.between(91,180).sum(),x.between(181,365).sum()]
    return pd.DataFrame({'timing_bin':labels,'subjects':counts,'percent':np.array(counts)/len(m)*100})

def near_mci_index(c, selected, visits, mci_value, max_days=90):
    """Biomarker available by a subsequent MCI assessment; index at that assessment.

    This avoids inventing event-free status inside a diagnostic interval. Index
    eligibility is temporary for counts only, never exported at participant level.
    """
    z = visits.join(selected[['time']].rename(columns={'time':'biomarker_time'}),on='sid',how='inner')
    delta = z.time-z.biomarker_time
    days = delta.dt.days if pd.api.types.is_timedelta64_dtype(delta) else delta
    z = z.loc[z.value.eq(mci_value) & days.between(0,max_days)]
    index = z.groupby('sid').time.min().rename('index_time')
    q = selected.join(index,how='inner')
    q = q.loc[q['last'].gt(q.index_time) & (q.event_time.isna() | q.event_time.gt(q.index_time))]
    return q

def xlsx_dictionary_text(path):
    """Read XLSX dictionary cell strings without a spreadsheet dependency."""
    with zipfile.ZipFile(path) as z:
        ns={'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
        strings=[]
        if 'xl/sharedStrings.xml' in z.namelist():
            root=ET.fromstring(z.read('xl/sharedStrings.xml'))
            strings=[''.join(n.itertext()) for n in root.findall('s:si',ns)]
        return '\n'.join(strings)

def integration_audit(raw, master, prefix, subject_column='RID'):
    """Check every nonmissing raw scalar survives its master key/JSON array.

    Missing+nonmissing duplicate cells can collapse to the nonmissing scalar.
    """
    index=master.set_index(['subject_id','visit_id'])
    joined=0; missing_keys=0; missing_values=0
    for row in raw.to_dict('records'):
        key=(str(row[subject_column]),str(row['VISCODE2']))
        if key not in index.index:
            missing_keys+=1; continue
        joined+=1
        dest=index.loc[key]
        for col,val in row.items():
            if str(val).strip().lower() in {'','nan','na','n/a','null'}: continue
            field=prefix+'__'+col
            if field not in dest: missing_values+=1; continue
            v=str(dest[field])
            try: candidates=json.loads(v) if v.startswith('[') else [v]
            except json.JSONDecodeError: candidates=[v]
            if str(val) not in [str(x) for x in candidates]: missing_values+=1
    return {'raw_rows':len(raw),'joined_raw_rows':joined,'missing_keys':missing_keys,'nonmissing_values_not_preserved':missing_values}
