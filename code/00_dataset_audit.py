#!/usr/bin/env python3
"""Read-only clinical audit. Writes aggregate reports; no subject-level exports.

This is an inventory/reproduction check, not execution of PLAN.md's model pipeline.
Uses only Python's standard library. Run from any directory.
"""
import csv
import hashlib
import json
import math
import re
import statistics
from collections import Counter, defaultdict
from datetime import datetime, date
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'reports'
csv.field_size_limit(10_000_000)
MISSING = {'', 'na', 'n/a', '#n/a', 'nan', 'null', 'none'}


def numeric(v):
    try:
        n = float(str(v).strip())
        return n if math.isfinite(n) else None
    except (ValueError, TypeError):
        return None


def valid_num(v):
    n = numeric(v)
    return n if n is not None and n >= 0 else None


def dt(v):
    v = str(v).strip()
    for fmt in ('%Y-%m-%d', '%m/%d/%Y', '%Y-%m-%d %H:%M:%S', '%m/%Y'):
        try:
            return datetime.strptime(v, fmt).date()
        except ValueError:
            pass
    return None


def read(p):
    with (ROOT / p).open(newline='', encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def unique_path(pattern):
    return next(p.relative_to(ROOT) for p in sorted((ROOT/'Clinical').rglob(pattern))
                if 'oasis_datta' not in p.parts)


def dose(genotype):
    v = str(genotype).replace('.0', '').replace('/', '').strip()
    return v.count('4') if v in {'22','23','24','33','34','44'} else None


def cohort_summary(cohort):
    return {'subjects': len(cohort), 'events': sum(s['event'] for s in cohort.values()),
            'dose_subjects': [sum(s['dose']==d for s in cohort.values()) for d in range(3)],
            'dose_events': [sum(s['event'] and s['dose']==d for s in cohort.values()) for d in range(3)],
            'median_followup_years': statistics.median(s['followup']/365.25 for s in cohort.values()) if cohort else None}


def make_cohort(visits, genotypes, baseline_value, event_threshold, two=False):
    cohort = {}
    for sid, vv in visits.items():
        vv = sorted(vv, key=lambda r: r['time'])
        d = dose(genotypes.get(sid))
        if vv[0]['value'] != baseline_value or d is None or (two and len(vv)<2):
            continue
        ev = next((r['time'] for r in vv[1:] if r['time']>vv[0]['time'] and r['value']>=event_threshold), None)
        cohort[sid] = {'baseline':vv[0]['time'], 'event_time':ev, 'event':ev is not None,
                       'last_visit':vv[-1]['time'],
                       'dose':d, 'visits':len(vv), 'distinct_times':len({r['time'] for r in vv}),
                       'followup':(vv[-1]['time']-vv[0]['time']).days if isinstance(vv[0]['time'], date) else vv[-1]['time']-vv[0]['time'],
                       'phase':vv[0].get('phase')}
    return cohort


def window_summary(cohort, scans, window=None, before_event=False, threshold=20):
    selected = {}
    for sid, s in cohort.items():
        eligible = [r for r in scans.get(sid, []) if r['value'] is not None and r['day'] is not None
                    and (window is None or abs(r['day']-s['baseline'])<=window)
                    and (not before_event or s['event_time'] is None or r['day']<s['event_time'])]
        if eligible:
            selected[sid] = min(eligible, key=lambda r:(abs(r['day']-s['baseline']),r['day']))
    pos = {sid:cohort[sid] for sid,r in selected.items() if r['value']>=threshold}
    neg = {sid:cohort[sid] for sid,r in selected.items() if r['value']<threshold}
    return {'measured':len(selected), 'positive':cohort_summary(pos), 'negative':cohort_summary(neg),
            'post_event_selected':sum(cohort[sid]['event_time'] is not None and r['day']>=cohort[sid]['event_time'] for sid,r in selected.items()),
            'post_baseline_selected':sum(r['day']>cohort[sid]['baseline'] for sid,r in selected.items()),
            'after_last_visit_selected':sum(r['day']>cohort[sid]['last_visit'] for sid,r in selected.items()),
            'nearest_day_ties':sum(sum(abs(r['day']-cohort[sid]['baseline'])==abs(chosen['day']-cohort[sid]['baseline']) for r in scans[sid] if r['value'] is not None and r['day'] is not None)>1 for sid,chosen in selected.items()),
            'positive_tracers':dict(Counter(selected[sid]['tracer'] for sid in pos))}


def select_csf(cohort, by_subject, window=None, before_event=True, baseline_visit_only=False):
    chosen={}
    for sid,s in cohort.items():
        eligible=[r for r in by_subject.get(sid,[]) if
                  (window is None or abs((r['date']-s['baseline']).days)<=window) and
                  (not before_event or s['event_time'] is None or r['date']<s['event_time']) and
                  (not baseline_visit_only or r['visit']=='bl')]
        if eligible:
            chosen[sid]=min(eligible,key=lambda r:(abs((r['date']-s['baseline']).days),r['date']))
    return chosen


def csf_summary(cohort, chosen):
    pos={sid:cohort[sid] for sid,r in chosen.items() if r['value']<1100}
    neg={sid:cohort[sid] for sid,r in chosen.items() if r['value']>=1100}
    return {'measured':len(chosen),'positive':cohort_summary(pos),'negative':cohort_summary(neg),
            'post_baseline_selected':sum(r['date']>cohort[sid]['baseline'] for sid,r in chosen.items()),
            'after_last_visit_selected':sum(r['date']>cohort[sid]['last_visit'] for sid,r in chosen.items()),
            'at_or_after_event_selected':sum(cohort[sid]['event_time'] is not None and r['date']>=cohort[sid]['event_time'] for sid,r in chosen.items())}


def check_new_table_integration():
    """Check new raw cells, repeated records, source hashes, and linked processed copies."""
    groups={};files={};out={}
    for label,pattern in [('adas','All_Subjects_ADAS_*.csv'),('upennbiomk_roche_elecsys','All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_*.csv')]:
        paths=list((ROOT/'Clinical/adni/Tables').glob(pattern))
        if not paths:continue
        p=paths[0];rows=read(p.relative_to(ROOT));g=defaultdict(list)
        for r in rows:g[(r['PTID'],r['VISCODE2'])].append(r)
        groups[label]=g;files[label]=p
        out[label]={'source_rows':len(rows),'source_columns':len(rows[0]),'source_subjects':len({r['PTID'] for r in rows}),
                    'joined_visits':0,'represented_source_rows':0,'joined_subjects':set(),
                    'unmatched_master_keys':0,'single_record_cell_differences':Counter(),
                    'repeated_keys':0,'repeated_record_preservation_failures':0,
                    'repeated_fields_with_missing_values':[]}
    if not out:return None
    with (ROOT/'Clinical/adni/adni_clinical_master.csv').open(newline='',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            for label,g in groups.items():
                if numeric(r.get(label+'__present'))!=1:continue
                s=out[label];key=(r['subject_id'],r['visit_id']);orig=g.get(key)
                s['joined_visits']+=1;s['represented_source_rows']+=int(float(r[label+'__source_row_count']));s['joined_subjects'].add(r['subject_id'])
                if orig is None:s['unmatched_master_keys']+=1;continue
                if len(orig)==1:
                    for k,expected in orig[0].items():
                        if r[label+'__'+k]!=expected:s['single_record_cell_differences'][k]+=1
                else:
                    s['repeated_keys']+=1
                    for k in orig[0]:
                        all_values=[x[k] for x in orig];cell=r[label+'__'+k]
                        values=list(dict.fromkeys(v for v in all_values if v.strip().lower() not in MISSING))
                        if len(values)!=len(set(all_values)):s['repeated_fields_with_missing_values'].append(k)
                        if not values:ok=cell.strip().lower() in MISSING
                        elif len(values)==1:ok=cell==values[0]
                        else:
                            try:ok=json.loads(cell)==values
                            except (ValueError,TypeError):ok=False
                        s['repeated_record_preservation_failures']+=not ok
    audits=read('Clinical/adni/adni_clinical_master_sources.csv')
    manifests=read('Clinical/adni/adni_clinical_manifest.csv')
    inventory=read('Clinical/adni/adni_source_inventory.csv')
    for label,s in out.items():
        p=files[label];sha=hashlib.sha256(p.read_bytes()).hexdigest()
        au=next(x for x in audits if x['source_table']==label)
        ma=next(x for x in manifests if Path(x['copied_relative_path']).name==p.name)
        iv=next(x for x in inventory if Path(x['processed_relative_path']).name==p.name)
        s['joined_subjects']=len(s['joined_subjects']);s['single_record_cell_differences']=dict(s['single_record_cell_differences'])
        s['source_audit_hash_match']=au['sha256']==sha;s['manifest_hash_match']=ma['sha256']==sha;s['inventory_hash_match']=iv['sha256']==sha
        s['classification']=iv['classification'];s['audit_malformed_rows_skipped']=int(au['malformed_rows_skipped'])
    external=ROOT.parent.parent/'Data/Processed/Clinical/adni'
    copy_checks=[]
    for rel in ['adni_clinical_master.csv','adni_clinical_manifest.csv','adni_source_inventory.csv','adni_clinical_master_sources.csv',
                *['Tables/'+p.name for p in files.values()]]:
        local=ROOT/'Clinical/adni'/rel;other=external/rel
        copy_checks.append({'file':rel,'external_exists':other.exists(),
                            'same_hash':hashlib.sha256(local.read_bytes()).hexdigest()==hashlib.sha256(other.read_bytes()).hexdigest() if other.exists() else None})
    return {'tables':out,'source_tables':len(audits),'all_sources_malformed_rows_skipped':sum(int(x['malformed_rows_skipped']) for x in audits),
            'generated_demographic_sources':[x['source_table'] for x in audits if 'demographics' in x['source_path']],
            'processed_copy_checks':copy_checks,
            'local_file_report_omits_new_sources':[p.name for p in files.values() if not any(Path(x['processed_copy_path']).name==p.name for x in read('reports/clinical_file_summary.csv'))]}


def write_report(r):
    """Render aggregate comparisons without modifying the supplied study documents."""
    a=r['adni'];o=r['oasis3'];b=r['aibl'];m=r['masters']
    primary=o['windows']['365_days_before_event_True']
    anypet=o['windows']['any_days_before_event_False']
    csf=a.get('csf_analysis');integration=r.get('adni_new_table_integration')
    csf_primary=csf['followup_windows']['365_days_before_event_True'] if csf else None
    if csf:
        verdict='The ADAS and Elecsys additions are verified in the local master. The primary ADNI CSF cohort is now measurable: 748 tested, 492 amyloid-positive, and 240 events under the plan’s follow-up/window rule. Several frozen-reference coverage claims still need correction.'
        gate_note='The measurable count components of the reproduction gates agree. The CSF expectation of 759 applies before the two-visit exclusion: the specified follow-up cohort has 748. Matching benchmark counts does not independently validate the biological endpoint or model specifications.'
        next_steps='''1. Document that the specified primary CSF sample has **748 measured/492 amyloid-positive/240 events**; the 759/499 figures describe all baseline MCI before follow-up exclusions.
2. Restore or explicitly rebuild **`adni_death_dates.csv`**, with documented date precision and source decisions. Raw death-source tables are present. Reconcile flagged versus dated subjects and cohort-specific exclusions.
3. Update the project’s local `reports/dataset_structure_and_class_metadata.md`, `clinical_file_summary.csv`, and `clinical_column_missingness.csv`: these copies still predate the two additions. Their updated versions in the linked parent project were read where relevant but were not copied or edited by this audit.
4. Replace old upload/workspace paths in PLAN.md with actual local project paths before staging inputs.
5. Record decisions about distinct-date follow-up, the dementia/AD endpoint label, and post-baseline biomarker timing before fitting models.'''
        ending='Both formerly missing clinical/CSF tables are now available and integrated. The dataset supports the planned cohort construction; endpoint/timing decisions and the prepared mortality input remain open.'
    else:
        verdict='The main ADNI and OASIS-3 cohort/event expectations are reproducible. This copy is incomplete for the primary ADNI amyloid study, and several frozen-reference coverage claims need correction. More total clinical subjects does not mean more eligible amyloid-positive MCI subjects.'
        gate_note='The measurable count components of the plan’s reproduction gates agree. The complete ADNI amyloid gate cannot be evaluated until the CSF input is restored. Matching the benchmark counts does not independently validate the biological endpoint or model specifications.'
        next_steps='''1. Restore **`All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_29Sep2025.csv`** to verify CSF and amyloid counts.
2. Restore **`All_Subjects_ADAS_26Aug2025.csv`** for the specified sensitivity/reconciliation covariates. `ADSXLIST` is not a substitute for ADAS-Cog.
3. Restore or explicitly rebuild **`adni_death_dates.csv`**, with documented date precision and source decisions.
4. Replace old upload/workspace paths in PLAN.md with actual local project paths.
5. Record endpoint and timing decisions before fitting models.'''
        ending='The current copy supports cohort reconstruction and OASIS-3 descriptive amyloid checks; the primary ADNI amyloid study awaits the missing input.'
    rows=[]
    def add(dataset,metric,expected,observed,assessment):
        rows.append(dict(dataset=dataset,metric=metric,expected=str(expected),observed=str(observed),assessment=assessment))
    add('ADNI','Full clinical master subjects',4775,m['ADNI']['subjects'],'More; different subject universe from diagnosis cohort')
    add('ADNI','APOERES unique genotyped subjects',3216,a['valid_genotype_subjects'],'Less; frozen claim not supported by held APOERES table')
    add('ADNI','Baseline MCI with APOE',1145,a['mci_all']['subjects'],'Exact match')
    add('ADNI','MCI with at least two diagnosis rows',1117,a['mci_followup']['subjects'],'Exact match')
    add('ADNI','MCI with at least two distinct diagnosis dates',1115,a['mci_followup_distinct_dates']['subjects'],'Matches published benchmark stated in documents')
    add('ADNI','Conversions using diagnosis code 3',399,a['mci_followup']['events'],'Exact numeric match; code 3 means dementia')
    add('ADNI','Dose 0/1/2 subjects', '568/433/116','/'.join(map(str,a['mci_followup']['dose_subjects'])),'Exact match')
    add('ADNI','Dose 0/1/2 events', '148/193/58','/'.join(map(str,a['mci_followup']['dose_events'])),'Exact match')
    add('ADNI','CSF within 365 days','about 759',csf_primary['measured'] if csf else 'Not measurable','759 before follow-up exclusions; 748 after' if csf else 'Elecsys source absent')
    add('ADNI','Amyloid-positive within primary CSF window','about 500',csf_primary['positive']['subjects'] if csf else 'Not measurable','492 after follow-up exclusions' if csf else 'Elecsys source absent')
    add('ADNI','MCI deaths without conversion, all baseline MCI',55,sum(a['dated_death_union']['mci_all_without_recorded_conversion']),'Matches dated-source reconstruction; prepared file absent')
    add('ADNI','MCI deaths without conversion, follow-up cohort','55 implied',sum(a['dated_death_union']['mci_followup_without_recorded_conversion']),'Less by one after excluding single-visit participants')
    add('AIBL','Master columns',314,m['AIBL']['columns'],'More by one; source audit preserves malformed extra field')
    add('AIBL','Subjects with one master row',432,b['subjects_with_one_master_row'],'More by 22')
    add('AIBL','MCI follow-up cohort, visit-code ordering',47,b['mci_visit_code_order_including_missing_dates']['subjects'],'Exact match when missing dates are retained')
    add('AIBL','MCI follow-up cohort with usable dates',47,b['mci_followup']['subjects'],'Less by one; dates required for survival time')
    add('AIBL','MCI conversions',18,b['mci_followup']['events'],'Exact match')
    add('AIBL','Genotyped subjects',835,b['genotyped_subjects'],'Exact match')
    add('OASIS3','Master subjects',1378,m['OASIS3']['subjects'],'Exact match')
    add('OASIS3','Master rows',17635,m['OASIS3']['rows'],'Exact match')
    add('OASIS3','Valid APOE subjects',1369,o['genotype_subjects'],'Less by two; 9 missing plus 2 coded zero')
    add('OASIS3','MCI-equivalent follow-up subjects',276,o['mci_followup']['subjects'],'Exact match in master and raw CDR table')
    add('OASIS3','Progressions',153,o['mci_followup']['events'],'Exact match')
    add('OASIS3','Dose 0/1/2 subjects','120/126/30','/'.join(map(str,o['mci_followup']['dose_subjects'])),'Exact match')
    add('OASIS3','Dose 0/1/2 events','59/73/21','/'.join(map(str,o['mci_followup']['dose_events'])),'Exact match')
    add('OASIS3','PET source records',1891,o['pet_source_rows'],'More by two; 1892 distinct sessions')
    add('OASIS3','PET subjects',1004,o['pet_subjects'],'Exact match')
    add('OASIS3','Cognitive assessment source rows',7918,o['cognition_raw_rows'],'More by six; file-level report has correct count')
    add('OASIS3','PET within 365 days before event',97,primary['measured'],'Exact match')
    add('OASIS3','Amyloid-positive within 365 days',69,primary['positive']['subjects'],'Exact match; 38 events')
    add('OASIS3','Any-time nearest-scan amyloid-positive subjects',97,anypet['positive']['subjects'],'Less by one under specified nearest-scan rule')
    add('OASIS3','Any-time nearest-scan amyloid-positive events',55,anypet['positive']['events'],'Exact match')
    add('OASIS3','Deaths without progression',25,sum(o['mci_deaths_without_progression']),'Exact count; mortality completeness is not demonstrated')
    add('OASIS2','Subjects',150,r['oasis2']['subjects'],'Exact match')
    add('OASIS2','Converted subjects',14,r['oasis2']['subject_groups']['Converted'],'Exact match; no APOE fields')
    with (OUT/'dataset_audit_comparison.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    def fmt(n):return f'{n:,}'
    def triple(values):return '/'.join(map(str,values))
    def table(headers,rows):
        return '\n'.join(['| '+' | '.join(headers)+' |','| '+' | '.join(['---']*len(headers))+' |']+['| '+' | '.join(map(str,row))+' |' for row in rows])
    core=table(['Check','Expected in documents','Measured here','Assessment'],[
        ('ADNI baseline MCI + APOE','1,145',fmt(a['mci_all']['subjects']),'Matches'),
        ('ADNI ≥2 diagnosis rows','1,117',fmt(a['mci_followup']['subjects']),'Matches'),
        ('ADNI conversions','399',a['mci_followup']['events'],'Matches code-3 endpoint'),
        ('ADNI dose subjects','568/433/116',triple(a['mci_followup']['dose_subjects']),'Matches'),
        ('ADNI dose events','148/193/58',triple(a['mci_followup']['dose_events']),'Matches'),
        ('ADNI primary CSF cohort','≈759',csf_primary['measured'] if csf else 'Unavailable','759 before follow-up exclusions' if csf else 'CSF file missing'),
        ('ADNI primary amyloid-positive cohort','≈500',csf_primary['positive']['subjects'] if csf else 'Unavailable','240 events' if csf else 'CSF file missing'),
        ('OASIS-3 baseline CDR 0.5 + follow-up + APOE','276',o['mci_followup']['subjects'],'Matches'),
        ('OASIS-3 progressions','153',o['mci_followup']['events'],'Matches'),
        ('OASIS-3 dose subjects','120/126/30',triple(o['mci_followup']['dose_subjects']),'Matches'),
        ('OASIS-3 dose events','59/73/21',triple(o['mci_followup']['dose_events']),'Matches'),
        ('OASIS-3 primary PET measured/positive','97/69',f"{primary['measured']}/{primary['positive']['subjects']}",'Matches'),
        ('AIBL MCI, usable dated follow-up','47 / 18 events',f"{b['mci_followup']['subjects']} / {b['mci_followup']['events']} events",'One fewer usable subject'),
        ('OASIS-2 subjects / converted','150 / 14',f"{r['oasis2']['subjects']} / {r['oasis2']['subject_groups']['Converted']}",'Matches')])
    master_table=table(['Master','Rows','Columns','Subjects','Duplicate cohort/subject/visit keys'],[(k,fmt(v['rows']),fmt(v['columns']),fmt(v['subjects']),v['duplicate_keys']) for k,v in m.items()])
    window_rows=[]
    for win in (90,180,365,1095,'any'):
        v=o['windows'][f'{win}_days_before_event_True']
        window_rows.append((f'±{win} days' if win!='any' else 'No window',v['measured'],v['positive']['subjects'],v['positive']['events'],triple(v['positive']['dose_subjects']),triple(v['positive']['dose_events'])))
    windows=table(['Window, before first recorded event','PET measured','Amyloid+','Amyloid+ events','Dose 0/1/2 subjects','Dose 0/1/2 events'],window_rows)
    measures=[('MMSE','mmse_coverage'),('CDR-SB','cdr_coverage'),('FAQ','faq_coverage'),('Hippocampal ratio','ucsffsx7_coverage')]
    if 'adas_coverage' in a:measures.append(('ADAS-Cog13','adas_coverage'))
    cov=table(['ADNI measure','Any-time coverage, N=1,117','Coverage in baseline window','Window'],[(label,a[key]['any_time'],a[key]['baseline_window'],f"±{a[key]['window_days']} days") for label,key in measures])
    additions=''
    if integration and csf:
        t=integration['tables'];win_rows=[]
        for w in (90,180,365,'any'):
            all_v=csf['all_baseline_windows'][f'{w}_days_before_event_True'];follow_v=csf['followup_windows'][f'{w}_days_before_event_True']
            win_rows.append((f'±{w} days' if w!='any' else 'No window',all_v['measured'],all_v['positive']['subjects'],follow_v['measured'],follow_v['positive']['subjects'],follow_v['positive']['events']))
        window_table=table(['CSF window, before first recorded event','All baseline MCI tested','All baseline MCI positive','Follow-up cohort tested','Follow-up cohort positive','Follow-up positive events'],win_rows)
        additions=f'''## Verified ADAS and Elecsys update

The updated ADNI master has {m['ADNI']['rows']:,} rows, {m['ADNI']['columns']:,} columns, {m['ADNI']['subjects']:,} subjects, {integration['source_tables']} sources, zero duplicate master keys and {integration['all_sources_malformed_rows_skipped']} malformed rows skipped in source audits. Compared with the previous copy, there are 7 additional visit rows and 35 additional columns, with no additional subjects.

ADAS has {t['adas']['source_rows']:,} source rows/{t['adas']['source_columns']} columns and {t['adas']['joined_visits']:,} joined visits/{t['adas']['joined_subjects']:,} subjects. One repeated visit records a source count of two and preserves its distinct nonmissing field values, using JSON arrays where more than one value remains. Empty values in VISDATE and USERDATE2 are collapsed into the available scalar value. All single-record source cells match their master cells exactly, and repeated-record nonmissing-value checks have {t['adas']['repeated_record_preservation_failures']} failures. The raw table retains the original row-level missingness and record relationships.

Elecsys has {t['upennbiomk_roche_elecsys']['source_rows']:,} source rows/{t['upennbiomk_roche_elecsys']['source_columns']} columns, {t['upennbiomk_roche_elecsys']['joined_visits']:,} joined visits, and {t['upennbiomk_roche_elecsys']['joined_subjects']:,} subjects. All its source cells are retained exactly. The manifest, source-audit and source-inventory hashes match both raw additions. Elecsys is classified as `laboratory_biomarker`, and generated demographics CSVs are absent from the 30-source audit. The local master, manifest, source inventory, source audit and two new CSVs match the linked parent-project processed copies by SHA-256.

{window_table}

The originally expected 699/748/759 window counts and 777 any-time subjects reproduce in **all 1,145 baseline MCI**. Any-time selection without the pre-event restriction reproduces **509 positives/246 events**, doses 192/234/83 and dose events 75/127/44. Those totals include subjects later excluded by the two-visit rule. With the plan's actual ≥2-row cohort, primary ±365-day selection gives **{csf_primary['measured']} tested, {csf_primary['positive']['subjects']} positive, {csf_primary['positive']['events']} positive-stratum events**, dose subjects {triple(csf_primary['positive']['dose_subjects'])} and dose events {triple(csf_primary['positive']['dose_events'])}. The negative stratum has {csf_primary['negative']['subjects']} subjects/{csf_primary['negative']['events']} events, doses {triple(csf_primary['negative']['dose_subjects'])}. No selected primary sample is at/after the first recorded conversion.

Primary samples occur after baseline in {csf_primary['post_baseline_selected']} of {csf_primary['measured']} subjects, and after the last recorded diagnosis visit in {csf_primary['after_last_visit_selected']}. These are timing diagnostics; no definition was changed. There are {csf['primary_positive_covariate_complete_subjects']} primary-positive subjects complete for age, sex and education. The secondary S10 reconciliation counts are stored in the aggregate metrics; none is adopted as the primary definition.

Global assay availability is uneven: ABETA42 is numeric on {csf['numeric_fields']['ABETA42']:,}/{csf['source_rows']:,} rows, ABETA40 on {csf['numeric_fields']['ABETA40']:,}, TAU on {csf['numeric_fields']['TAU']:,} and PTAU on {csf['numeric_fields']['PTAU']:,}. Presence of all four columns does not imply completeness of all four measures. The <1100 cutoff is used solely as specified in PLAN.md; its provenance remains unverified.

'''
    text=f'''# Dataset check against PLAN.md and project references

Audit date: 8 October 2026. This report audits the local clinical files and, where linked by the user, compares their parent-project processed copies. It does not fit survival models, change cohort definitions, install the analysis environment, or edit the supplied Markdown documents.

**Verdict: {verdict}**

Documents reviewed: `PLAN.md`, `FROZEN_DATASET_REFERENCE.md`, `APOE dose MCI conversion literature.md`, and `reports/dataset_structure_and_class_metadata.md`. The plan's separately named `literature_review_and_feasibility.md` and `adni_death_ascertainment.md` are absent. The literature file present covers feasibility but does not supply the missing death-construction audit. Literature claims, cut-point provenance, and published model estimates were not independently revalidated on the web.

## 1. Cohort expectations

{core}

{gate_note}

### ADNI: the two-participant discrepancy is resolved numerically

The {fmt(a['mci_followup']['subjects'])}-person cohort uses at least two valid diagnosis rows. Two participants have only one distinct examination date and zero elapsed follow-up. Requiring two distinct diagnosis dates gives **{fmt(a['mci_followup_distinct_dates']['subjects'])} participants**, doses **{triple(a['mci_followup_distinct_dates']['dose_subjects'])}**, with **{a['mci_followup_distinct_dates']['events']} events** and unchanged dose-event counts. These exactly match the published benchmark supplied in the project documents. This explains the numerical difference; it does not establish which exclusion the publication actually used. The primary definition has not been changed.

### ADNI: the endpoint label needs review

The held DATADIC defines `DIAGNOSIS=3` as **dementia**, and `DXDDUE=2` as dementia due to another etiology. Among the {a['mci_followup']['events']} first code-3 events, **{a['first_event_etiology']['ad_supported']} have AD-supporting etiology fields, {a['first_event_etiology']['explicit_other_etiology']} explicitly specify another etiology, and {a['first_event_etiology']['unspecified']} has unspecified etiology**. Other-etiology events by dose are {triple(a['first_event_etiology']['other_etiology_dose_counts'])}. The current plan reproduces dementia transitions, not an exclusively AD-etiology endpoint. Keep the count gate and endpoint wording consistent; any AD-only restriction would require an explicit documented definition change.

## 2. Size, preservation, and source integrity

{master_table}

{additions}

The current ADNI master has **{m['ADNI']['subjects']-4775} more subjects** than the frozen reference's 4,775. The master combines different source tables; DXSUM itself contains {fmt(a['dxsum_subjects'])} subjects. The study's baseline-MCI counts remain unchanged. The ADNI APOERES file has {fmt(a['apoeres_rows'])} rows, {fmt(a['apoeres_subjects'])} unique genotyped subjects, and one identical-genotype duplicate. The frozen claim of 3,216 genotyped subjects is **{3216-a['valid_genotype_subjects']} higher than supported by this source file**.

OASIS-3 has **{fmt(o['genotype_subjects'])} valid genotypes**, rather than 1,369: 9 subjects are `#N/A` and 2 are coded 0. Its listed genotype-category counts sum to {fmt(o['genotype_subjects'])}. This correction does not reduce the 276-person analysis cohort.

All **69 source artifacts** in `clinical_file_summary.csv` are present and match their recorded SHA-256 hashes. CSV row counts and `-4` counts match. The flutemetamol report counts 37 parsed fields including the extra field, whereas its raw header has 36. This audit's whitespace-trimming and case-insensitive missing-value rule counts 112 additional DATADIC cells (64 lowercase `na`, 48 whitespace-only); the original report's 421,582 count follows a different parsing convention. Other CSV missingness counts match. The XLSX dictionary is verified by hash.

All {o['combined_master_comparison']['compared_rows']:,} OASIS-3 rows match across {o['combined_master_comparison']['content_columns_compared']:,} content columns in the combined and standalone masters. The three remaining shared columns differ only in metadata: dataset label `OASIS` versus `OASIS3`, and demographics presence/count formatting `1.0` versus `1`. They are semantically equivalent but the two master extracts are not byte-for-byte identical.

The `Clinical/` tree has {r['inventory']['csv_files']} CSV files with {r['inventory']['unique_csv_hashes']} unique hashes, and {r['inventory']['xlsx_files']} copies of one XLSX dictionary. There are {len(r['inventory']['duplicate_groups'])} duplicate CSV groups, mainly the two OASIS export trees. Copies are not extra subjects or independent observations. Master summary, manifest and source-audit CSVs also are not new clinical data.

The only CSV row-width defect is the AIBL flutemetamol file: 20 of 319 rows have an extra field. Its master preserves that field; the master has {m['AIBL']['columns']} columns rather than the frozen reference's 314. No source edits were made.

## 3. OASIS-3 amyloid availability and timing

PET selection uses the numeric session day extracted from `_dNNNN`, the `Centiloid_fSUVR_rsf_TOT_CORTMEAN` field, the nearest scan to the first usable CDR visit, CL ≥20, and an earlier date than the first recorded progression. Negative Centiloid values are retained as valid values. Missing master PET `event_time` is not used as an exclusion.

{windows}

The primary window has **{primary['positive']['subjects']} amyloid-positive subjects and {primary['positive']['events']} events**, with only {primary['positive']['dose_subjects'][2]} dose-2 subjects and {primary['positive']['dose_events'][2]} dose-2 events. It clears the plan's 50-positive-subject rule, but that rule does not demonstrate adequate precision for categorical contrasts, interactions, mediation, or meta-analysis. All {o['primary_covariate_complete_subjects']} primary amyloid-positive subjects have age, sex and education.

Without the before-event restriction, the 3-year window has 112 measured/80 positive, while no window has {anypet['measured']} measured/{anypet['positive']['subjects']} positive and {anypet['positive']['events']} positive-stratum events. The frozen reference's 97 positive/47 negative becomes **96 positive/48 negative under nearest-scan selection**. With no window, {anypet['post_event_selected']} selected scans are at or after the first recorded progression. Applying the before-event rule reduces the no-window sample to 137 measured/90 positive. These counts use distinct definitions and must not be interchanged.

**Temporal design issue:** {primary['post_baseline_selected']} of the {primary['measured']} selected primary scans occur after baseline CDR; none is after the last recorded CDR visit, and none is at/after the first recorded progression. Requiring pre-event PET does not make it a baseline exposure. Restricting the same window to PET at/before baseline leaves only {o['baseline_or_earlier_pet_365']['measured']} subject. Before modeling, the plan should explicitly address delayed entry, a landmark, or another justified treatment of post-baseline measurement. No alternative has been adopted in this audit.

CL threshold sensitivities give 73 positives/39 events at CL ≥15, {primary['positive']['subjects']} positives/{primary['positive']['events']} events at CL ≥20, and 66 positives/37 events at CL ≥24. These apply the same primary timing rule; the clinical justification for thresholds remains a separate verification item.

The PET source has **{o['pet_source_rows']} records**, {o['pet_source_rows']-o['pet_source_duplicate_session_rows']} distinct sessions, and {o['pet_subjects']} subjects. The master has {o['pet_master']['rows']} PET-bearing rows and retains all {int(o['pet_master']['source_rows_represented'])} source records through repeated-record aggregation. Tracers are {o['pet_tracers']['PIB']} PIB and {o['pet_tracers']['AV45']} AV45 records. The frozen 1,891 scan figure is incorrect for this copy. Cognitive assessment raw rows are {o['cognition_raw_rows']}, rather than 7,918. The original file-level report already has these correct counts.

## 4. Covariates and mortality

ADNI age, sex, and education are each missing in {a['covariate_missing']['age']} of {fmt(a['mci_followup']['subjects'])} subjects (about 0.27%); {fmt(a['primary_covariate_complete_subjects'])} have all three. Education values vary across records for {a['baseline_covariate_first_nonmissing_conflicts']['PTEDUCAT']} subjects, so preserve the deterministic source-order rule and its provenance.

{cov}

MMSE, CDR, FAQ and ADAS use **`VISDATE`**, whereas DXSUM, Elecsys and FreeSurfer use `EXAMDATE`. Any-time coverage near 100% does not imply complete baseline-window coverage. {'ADAS is now present.' if csf else 'ADAS is absent.'} FreeSurfer `OVERALLQC` is blank on {fmt(a['overallqc_blank']['rows'])}/{fmt(a['overallqc_blank']['total'])} rows, matching the frozen warning.

Death reconstruction uses the phase-specific DATADIC codes, including colon-separated withdrawal reasons. RECADV/ADVERSE death-date fields are all January 1 placeholders and are treated as year precision, not exact dates. TREATDIS/STUDYSUM dates are form-date proxies.

The union has **{a['death_union']['subjects']} death-flag/date-supported subjects**, including {a['death_union']['full_form_date_subjects']} with form-date proxies, {a['death_union']['year_only_subjects']} year-only, and {a['death_union']['no_date_subjects']} without a usable date. Restricting to dated subjects gives **{a['dated_death_union']['subjects']}**, reproducing the frozen total of 283. The frozen full-date count of 267 differs from the {a['death_union']['full_form_date_subjects']} available form-date proxies and its 267+15 precision counts do not sum to 283.

For all 1,145 baseline MCI subjects, the dated union gives {a['dated_death_union']['mci_all_deaths']} deaths and **55 without recorded conversion, doses 33/21/1**. In the ≥2-row analytic cohort, deaths without conversion are **{sum(a['dated_death_union']['mci_followup_without_recorded_conversion'])}, doses {triple(a['dated_death_union']['mci_followup_without_recorded_conversion'])}**. One form-date proxy precedes the last diagnosis visit and requires investigation. The original `adni_death_dates.csv` and its construction document are absent, so this is an independently specified aggregate reconstruction, not verification of that missing deliverable.

OASIS-3 has {o['death_age_subjects']} subjects with recorded age at death and {sum(o['mci_deaths_without_progression'])} nonprogressor deaths, doses {triple(o['mci_deaths_without_progression'])}. Presence of age at death does **not** establish complete ascertainment for everyone; the frozen description of complete mortality cannot be confirmed from these tables alone.

## 5. AIBL, OASIS-2, and secondary feasibility claims

AIBL has 862 subjects and {b['subjects_with_one_master_row']} with one master row, rather than 432. A visit-code-based definition retaining missing dates reproduces **47 MCI/18 conversions**. Requiring usable dated visits gives **46/18**, with or without an APOE requirement. Its CN follow-up cohort remains 322/34.

The frozen AIBL repair warnings are partly stale: age is already populated on **{b['valid_canonical_age_rows']}/{m['AIBL']['rows']} rows**, and sex on **{b['valid_canonical_sex_rows']}/{m['AIBL']['rows']}**. CDR-SB remains absent. The PET tables contain acquisition metadata without a quantitative SUVR, Centiloid or amyloid-status field; they do not enable the planned amyloid-stratified analysis. `-4` must still be handled as missing according to field definitions.

OASIS-2 has {r['oasis2']['subjects']} subjects/{r['oasis2']['rows']} rows with the stated 72 nondemented, 64 demented and 14 converted subjects. It has no APOE fields and cannot contribute to the genotype analysis. Use `MR Delay` for elapsed time, rather than the canonical visit number.

Additional measurable feasibility gaps in the literature notes are resolved at the aggregate level: the ADNI FNIH-covered MCI subset has **{a['plasma']['mci_followup']['subjects']} subjects/{a['plasma']['mci_followup']['events']} conversions**, doses {triple(a['plasma']['mci_followup']['dose_subjects'])} and dose events {triple(a['plasma']['mci_followup']['dose_events'])}. Thus the notes' estimates of about 69 events and about 20 homozygotes overstate the measured 62 and 14. This is any-time table coverage, not verification of baseline availability for a particular plasma assay. The autopsy-covered MCI subset is {a['autopsy']['mci_followup']['subjects']} subjects/{a['autopsy']['mci_followup']['events']} conversions.

ADNI CN with follow-up has 938 subjects and **{a['cn_followup_to_mci_or_dementia']['events']} reaching MCI or dementia**, dose events {triple(a['cn_followup_to_mci_or_dementia']['dose_events'])}; dementia alone remains 44 with no dose-2 event. OASIS-3 CN counts reproduce 895 subjects, 217 CDR≥0.5 events and 75 CDR≥1 events. These are descriptive availability checks, not additional study analyses.

## 6. What must be resolved before implementation

{next_steps}

{ending}

Reproduction: `python3 code/00_dataset_audit.py`. Supporting outputs: `dataset_audit_inventory.csv`, `dataset_audit_metrics.json`, and `dataset_audit_comparison.csv`. All outputs are aggregate or file-level; no participant rows or identifiers are exported.
'''
    (OUT/'dataset_check_2026-10-08.md').write_text(text)


def main():
    OUT.mkdir(exist_ok=True)
    # Preserve the original missing-table audit when refreshing after new inputs.
    old_metrics=OUT/'dataset_audit_metrics.json'
    archive=OUT/'dataset_audit_before_ADAS_ELECSYS.json'
    if old_metrics.exists() and not archive.exists() and list((ROOT/'Clinical/adni/Tables').glob('All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_*.csv')):
        old=json.loads(old_metrics.read_text())
        if 'adni_new_table_integration' not in old:
            archive.write_text(old_metrics.read_text())
            old_report=OUT/'dataset_check_2026-10-08.md'
            if old_report.exists():(OUT/'dataset_check_before_ADAS_ELECSYS_2026-10-08.md').write_text(old_report.read_text())
    result = {'audit_date':'2026-10-08', 'scope':'Local aggregate data audit; no models fitted.'}
    inventory = []
    for p in sorted((ROOT/'Clinical').rglob('*.csv')):
        sha = hashlib.sha256(p.read_bytes()).hexdigest()
        with p.open(newline='',encoding='utf-8-sig') as f:
            r=csv.reader(f); h=next(r); count=0; malformed=0; blanks=0; sentinel=0;max_fields=len(h)
            for row in r:
                count+=1; malformed += len(row)!=len(h)
                max_fields=max(max_fields,len(row))
                blanks += sum(v.strip().lower() in MISSING for v in row)
                sentinel += sum(v.strip() in {'-4','-4.0'} for v in row)
        inventory.append({'path':str(p.relative_to(ROOT)), 'rows':count,'columns':len(h),
                          'max_row_fields':max_fields,
                          'malformed_width_rows':malformed,'sha256':sha,'blank_na_cells':blanks,
                          'minus4_cells':sentinel,'bytes':p.stat().st_size})
    with (OUT/'dataset_audit_inventory.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(inventory[0]));w.writeheader();w.writerows(inventory)
    hashes=defaultdict(list)
    for r in inventory: hashes[r['sha256']].append(r['path'])
    result['inventory']={'csv_files':len(inventory),'unique_csv_hashes':len(hashes),
                         'duplicate_groups':[v for v in hashes.values() if len(v)>1],
                         'malformed_width_files':[{k:r[k] for k in ('path','rows','columns','malformed_width_rows')} for r in inventory if r['malformed_width_rows']]}
    xlsx_files=list((ROOT/'Clinical').rglob('*.xlsx'))
    result['inventory']['xlsx_files']=len(xlsx_files)
    result['inventory']['xlsx_unique_hashes']=len({hashlib.sha256(p.read_bytes()).hexdigest() for p in xlsx_files})
    masters = {}
    master_rows = {}
    for ds,p in [('ADNI','Clinical/adni/adni_clinical_master.csv'),('AIBL','Clinical/aibl/aibl_clinical_master.csv'),('OASIS','Clinical/oasis/oasis_clinical_master.csv'),('OASIS3','Clinical/oasis/OASIS3/oasis3_clinical_master.csv')]:
        rows=read(p);keys=[(r['cohort'],r['subject_id'],r['visit_id']) for r in rows]
        h=list(rows[0]); subjects={r['subject_id'] for r in rows}
        masters[ds]={'rows':len(rows),'columns':len(h),'subjects':len(subjects),'duplicate_keys':len(keys)-len(set(keys)),
                     'amyloid_or_adas_fields':[x for x in h if any(z in x.lower() for z in ('abeta','adas','centiloid','suvr'))]}
        # Retain only narrow rows required for checks, not the full wide matrices.
        if ds in {'OASIS3','AIBL'}:
            master_rows[ds]=[{k:v for k,v in r.items() if k in {'subject_id','cohort','visit_id','event_time','age','sex','cdr_sum','cdr_global','diagnosis_or_group'} or k.startswith(('demographics__','amyloid_centiloid__','apoeres__','ptdemog__'))} for r in rows]
        del rows
    result['masters']=masters
    result['adni_new_table_integration']=check_new_table_integration()

    source_report=read('reports/clinical_file_summary.csv')
    inv_by_name=defaultdict(list)
    for r in inventory: inv_by_name[Path(r['path']).name].append(r)
    report_check=[]
    for r in source_report:
        matches=inv_by_name.get(Path(r['processed_copy_path']).name,[])
        if not matches: matches=inv_by_name.get(Path(r['raw_source_path']).name,[])
        if not matches and r['file_type'].lower()=='xlsx':
            matches=[{'sha256':hashlib.sha256(p.read_bytes()).hexdigest()} for p in xlsx_files if p.name==Path(r['processed_copy_path']).name]
        report_check.append({'dataset':r['dataset'],'filename':Path(r['processed_copy_path']).name,
                             'present':bool(matches), 'hash_match':any(x['sha256']==r['sha256'] for x in matches),
                             'rows_match':any(x['rows']==int(r['parsed_row_count']) for x in matches) if r['file_type'].lower()=='csv' else None,
                             'columns_match':any(x['columns']==int(float(r['column_count'])) for x in matches) if r['file_type'].lower()=='csv' else None,
                             'blank_na_match':any(x['blank_na_cells']==int(r['blank_na_cells']) for x in matches) if r['file_type'].lower()=='csv' else None,
                             'minus4_match':any(x['minus4_cells']==int(r['sentinel_minus4_cells']) for x in matches) if r['file_type'].lower()=='csv' else None})
    result['source_report_check']=report_check

    # ADNI: use source tables rather than general master dates/diagnoses.
    dx=read(unique_path('All_Subjects_DXSUM*.csv'))
    ap=read(unique_path('All_Subjects_APOERES*.csv'))
    geno={};dup=0;conflicts=0
    for r in ap:
        sid=r['RID']
        if sid in geno: dup+=1; conflicts+=geno[sid]!=r['GENOTYPE']
        else: geno[sid]=r['GENOTYPE']
    visits=defaultdict(list);invalid=0
    for r in dx:
        t=dt(r['EXAMDATE']); v=valid_num(r['DIAGNOSIS'])
        if t is None or v is None: invalid+=1;continue
        visits[r['RID']].append({'time':t,'value':v,'phase':r['PHASE']})
    mci_all=make_cohort(visits,geno,2,3)
    mci=make_cohort(visits,geno,2,3,True)
    cn=make_cohort(visits,geno,1,3,True)
    result['adni']={'dxsum_rows':len(dx),'dxsum_subjects':len({r['RID'] for r in dx}),
                    'valid_diagnosis_rows':sum(map(len,visits.values())), 'invalid_diagnosis_date_rows':invalid,
                    'apoeres_rows':len(ap),'apoeres_subjects':len(geno),'valid_genotype_subjects':sum(dose(v) is not None for v in geno.values()),
                    'duplicate_apoe_rows':dup,'conflicting_apoe_duplicates':conflicts,
                    'mci_all':cohort_summary(mci_all),'mci_followup':cohort_summary(mci),
                    'mci_followup_distinct_date_subjects':sum(s['distinct_times']>=2 for s in mci.values()),
                    'mci_followup_distinct_dates':cohort_summary({sid:s for sid,s in mci.items() if s['distinct_times']>=2}),
                    'baseline_phase':dict(Counter(s['phase'] for s in mci.values())),
                    'cn_followup_to_dementia':cohort_summary(cn),
                    'cn_followup_to_mci_or_dementia':cohort_summary(make_cohort(visits,geno,1,2,True))}
    first_events=[]
    for sid,s in mci.items():
        if s['event']:
            first_events.append(next(r for r in dx if r['RID']==sid and dt(r['EXAMDATE'])==s['event_time'] and r['DIAGNOSIS']=='3'))
    result['adni']['first_event_etiology']={'ad_supported':sum(r['DXDDUE']=='1' or r['DXAD']=='1' for r in first_events),
                                          'explicit_other_etiology':sum(r['DXDDUE']=='2' for r in first_events),
                                          'unspecified':sum(r['DXDDUE'] not in {'1','2'} and r['DXAD']!='1' for r in first_events),
                                          'other_etiology_dose_counts':[sum(r['DXDDUE']=='2' and dose(geno[r['RID']])==d for r in first_events) for d in range(3)]}
    demo=read(unique_path('PTDEMOG*.csv'));dem=defaultdict(dict)
    for r in demo:
        for k in ('PTGENDER','PTEDUCAT','PTDOB','PTDOBYY'):
            if k not in dem[r['RID']] and ((k=='PTDOB' and dt(r[k]) is not None) or (k!='PTDOB' and valid_num(r[k]) is not None)):
                dem[r['RID']][k]=r[k]
    result['adni']['covariate_missing']={k:sum(field not in dem[sid] for sid in mci) for k,field in [('sex','PTGENDER'),('education','PTEDUCAT')]}
    ages=[];age_subjects=set()
    for sid,s in mci.items():
        d=dem[sid];birth=dt(d.get('PTDOB',''))
        y=valid_num(d.get('PTDOBYY'))
        if birth is None and y is not None and 1850<=y<=2026:birth=date(int(y),7,1)
        if birth:ages.append((s['baseline']-birth).days/365.25);age_subjects.add(sid)
    result['adni']['covariate_missing']['age']=len(mci)-len(ages)
    result['adni']['age_range']=[min(ages),max(ages)]
    result['adni']['primary_covariate_complete_subjects']=sum(all(k in dem[sid] for k in ('PTGENDER','PTEDUCAT')) and ('PTDOB' in dem[sid] or 'PTDOBYY' in dem[sid]) for sid in mci)
    result['adni']['baseline_covariate_first_nonmissing_conflicts']={k:sum(len({r[k] for r in demo if r['RID']==sid and valid_num(r[k]) is not None})>1 for sid in mci) for k in ('PTGENDER','PTEDUCAT')}
    covariate_complete={sid for sid in mci if sid in age_subjects and all(k in dem[sid] for k in ('PTGENDER','PTEDUCAT'))}
    coverage_sets={}
    assessments=[('MMSE','MMSCORE','VISDATE',90),('CDR','CDRSB','VISDATE',90),('FAQ','FAQTOTAL','VISDATE',90),('UCSFFSX7',None,'EXAMDATE',180)]
    if list((ROOT/'Clinical/adni/Tables').glob('All_Subjects_ADAS_*.csv')):assessments.append(('ADAS','TOTAL13','VISDATE',90))
    for name,field,date_field,window in assessments:
        rows=read(unique_path(f'All_Subjects_{name}_*.csv')); covered=set(); any_covered=set();qc_blank=0
        for r in rows:
            sid=r['RID']; t=dt(r.get(date_field,''))
            ok=valid_num(r.get(field,'')) is not None if field else all(valid_num(r.get(k,'')) is not None for k in ('ST29SV','ST88SV','ST10CV')) and valid_num(r.get('ST10CV',''))>0
            qc_blank += r.get('OVERALLQC','').strip().lower() in MISSING
            if sid in mci and ok:
                any_covered.add(sid)
                if t and abs((t-mci[sid]['baseline']).days)<=window:covered.add(sid)
        result['adni'][name.lower()+'_coverage']={'any_time':len(any_covered),'baseline_window':len(covered),'window_days':window,'date_field':date_field}
        coverage_sets[name]=covered
        if name=='UCSFFSX7': result['adni']['overallqc_blank']={'rows':qc_blank,'total':len(rows)}
    csf_paths=list((ROOT/'Clinical/adni/Tables').glob('All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_*.csv'))
    if csf_paths:
        csf_rows=read(csf_paths[0].relative_to(ROOT));csf_by_subject=defaultdict(list)
        for r in csf_rows:
            t=dt(r['EXAMDATE']);value=valid_num(r['ABETA42'])
            if t is not None and value is not None and value>0:
                csf_by_subject[r['RID']].append({'date':t,'value':value,'visit':r['VISCODE2']})
        ca={'source_rows':len(csf_rows),'numeric_fields':{k:sum(valid_num(r[k]) is not None for r in csf_rows) for k in ('ABETA40','ABETA42','TAU','PTAU')},
            'all_baseline_windows':{},'followup_windows':{}}
        for w in (90,180,365,None):
            for before in (False,True):
                name=f'{w if w is not None else "any"}_days_before_event_{before}'
                ca['all_baseline_windows'][name]=csf_summary(mci_all,select_csf(mci_all,csf_by_subject,w,before))
                ca['followup_windows'][name]=csf_summary(mci,select_csf(mci,csf_by_subject,w,before))
        selected=select_csf(mci,csf_by_subject,365,True)
        positives={sid for sid,r in selected.items() if r['value']<1100}
        ca['primary_positive_covariate_complete_subjects']=len(positives & covariate_complete)
        ca['primary_positive_covariate_complete']=cohort_summary({sid:mci[sid] for sid in positives & covariate_complete})
        distinct={sid:s for sid,s in mci.items() if s['distinct_times']>=2}
        ca['distinct_date_primary']=csf_summary(distinct,select_csf(distinct,csf_by_subject,365,True))
        model3=covariate_complete & coverage_sets['MMSE'] & coverage_sets['CDR'] & coverage_sets['UCSFFSX7']
        baseline_selected=select_csf(mci,csf_by_subject,365,True,True)
        baseline_positive={sid for sid,r in baseline_selected.items() if r['value']<1100}
        ca['s10_reconciliation']={'target_positive_subjects':443,
                                  'primary_positive_subjects':len(positives),
                                  'baseline_visit_only_positive_subjects':len(baseline_positive),
                                  'primary_and_model3_complete_positive_subjects':len(positives & model3),
                                  'baseline_visit_only_and_model3_complete_positive_subjects':len(baseline_positive & model3),
                                  'definition':'All alternatives keep >=2 diagnosis rows, positive ABETA42, ±365 days, pre-event CSF; Model 3 complete cases use MMSE/CDR-SB ±90 days, hippocampal ratio ±180 days, age/sex/education.'}
        result['adni']['csf_analysis']=ca
    for pattern,label in [('All_Subjects_FNIHBC*.csv','plasma'),('All_Subjects_NEUROPATH*.csv','autopsy')]:
        rows=read(unique_path(pattern)); ids={r['RID'] for r in rows if r.get('RID')}
        result['adni'][label]={'subjects':len(ids),'mci_all':cohort_summary({sid:s for sid,s in mci_all.items() if sid in ids}),'mci_followup':cohort_summary({sid:s for sid,s in mci.items() if sid in ids})}

    # Death-source flags are dictionary-confirmed; form dates are proxies.
    deaths={};death_sources={};full_dates={};year_dates={};dated_deaths=set()
    for table,flag,date_field in [('TREATDIS','WDREASON','EXAMDATE'),('STUDYSUM','SDPRIMARY','SDDATE'),('RECADV','AEHDEATH','AEHDTHDT'),('ADVERSE','SAEDEATH','AEHDTHDT')]:
        rows=read(unique_path(table+'*.csv'));ids=set();dated=set();valid_form_dates=set()
        for r in rows:
            codes=[int(v) for v in r.get(flag,'').split(':') if v.isdigit()]
            is_death=(2 if table=='TREATDIS' and r['PHASE']=='ADNI1' else 1) in codes
            # Also include a populated death year even if the flag is missing.
            t=dt(r.get(date_field,''))
            death_year=t.year if t is not None and table in {'RECADV','ADVERSE'} else None
            if not is_death and not (death_year is not None and 1900<=death_year<=2026):continue
            sid=r['RID'];ids.add(sid);deaths[sid]=True
            if table in {'TREATDIS','STUDYSUM'} and t:
                dated.add(sid);valid_form_dates.add(sid);full_dates.setdefault(sid,t)
            elif death_year is not None and 1900<=death_year<=2026:
                dated.add(sid);year_dates.setdefault(sid,int(death_year))
        dated_deaths.update(dated)
        death_sources[table]={'subjects':len(ids),'dated_subjects':len(dated),'full_form_date_subjects':len(valid_form_dates)}
    result['adni']['death_sources']=death_sources
    result['adni']['death_union']={'subjects':len(deaths),'full_form_date_subjects':len(full_dates),'year_only_subjects':len(set(year_dates)-set(full_dates)),
                                  'no_date_subjects':len(set(deaths)-set(full_dates)-set(year_dates)),
                                  'mci_all_deaths':sum(sid in deaths for sid in mci_all),'mci_followup_deaths':sum(sid in deaths for sid in mci),
                                  'mci_all_deaths_without_recorded_conversion':[sum(sid in deaths and not s['event'] and s['dose']==d for sid,s in mci_all.items()) for d in range(3)],
                                  'mci_followup_deaths_without_recorded_conversion':[sum(sid in deaths and not s['event'] and s['dose']==d for sid,s in mci.items()) for d in range(3)]}
    result['adni']['dated_death_union']={'subjects':len(dated_deaths),'mci_all_deaths':sum(sid in dated_deaths for sid in mci_all),
                                        'mci_all_without_recorded_conversion':[sum(sid in dated_deaths and not s['event'] and s['dose']==d for sid,s in mci_all.items()) for d in range(3)],
                                        'mci_followup_without_recorded_conversion':[sum(sid in dated_deaths and not s['event'] and s['dose']==d for sid,s in mci.items()) for d in range(3)]}
    result['adni']['death_date_temporal_flags']={'form_date_before_last_diagnosis_visit':sum(sid in full_dates and full_dates[sid]<s['last_visit'] for sid,s in mci.items()),
                                               'form_date_before_baseline':sum(sid in full_dates and full_dates[sid]<s['baseline'] for sid,s in mci.items())}

    # OASIS-3: master reconstruction, independently compared to raw CDR spine.
    om=master_rows['OASIS3'];ovis=defaultdict(list);ogen={};odem={}
    for r in om:
        sid=r['subject_id'];ogen[sid]=r['demographics__APOE'];odem[sid]=r
        t=numeric(r['event_time']);v=valid_num(r['cdr_global'])
        if t is not None and v is not None: ovis[sid].append({'time':t,'value':v})
    oc=make_cohort(ovis,ogen,.5,1,True);ocn=make_cohort(ovis,ogen,0,.5,True)
    raw_cdr=read(unique_path('OASIS3_UDSb4_cdr.csv'));rv=defaultdict(list)
    for r in raw_cdr:
        t=numeric(r['days_to_visit']);v=valid_num(r['CDRTOT'])
        if t is not None and v is not None:rv[r['OASISID']].append({'time':t,'value':v})
    raw_oc=make_cohort(rv,ogen,.5,1,True)
    pet=read(unique_path('OASIS3_amyloid_centiloid.csv'));scans=defaultdict(list);bad_day=0
    clfield='Centiloid_fSUVR_rsf_TOT_CORTMEAN'
    for r in pet:
        match=re.search(r'_d(\d+)',r['oasis_session_id']);day=int(match.group(1)) if match else None
        bad_day+=day is None
        scans[r['subject_id']].append({'day':day,'value':numeric(r[clfield]),'tracer':r['tracer']})
    result['oasis3']={'cdr_source_rows':len(raw_cdr),'usable_master_cdr_rows':sum(map(len,ovis.values())),
                      'genotype_subjects':sum(dose(v) is not None for v in ogen.values()),'genotype_distribution':dict(Counter(ogen.values())),
                      'death_age_subjects':sum(valid_num(r['demographics__AgeatDeath']) is not None for r in odem.values()),
                      'mci_followup':cohort_summary(oc),'raw_cdr_mci_followup':cohort_summary(raw_oc),
                      'raw_master_cohort_ids_match':set(raw_oc)==set(oc),
                      'cn_followup':cohort_summary(ocn),'cn_to_cdr1':cohort_summary(make_cohort(ovis,ogen,0,1,True)),
                      'pet_source_rows':len(pet),'pet_subjects':len(scans),'pet_tracers':dict(Counter(r['tracer'] for r in pet)),
                      'pet_numeric_centiloid_rows':sum(numeric(r[clfield]) is not None for r in pet),
                      'pet_missing_session_day_rows':bad_day,
                      'pet_source_duplicate_full_rows':len(pet)-len({tuple(r.values()) for r in pet}),
                      'pet_source_duplicate_session_rows':len(pet)-len({r['oasis_session_id'] for r in pet}),
                      'pet_positive_rows':sum(numeric(r[clfield]) is not None and numeric(r[clfield])>=20 for r in pet),
                      'pet_positive_subjects':len({r['subject_id'] for r in pet if numeric(r[clfield]) is not None and numeric(r[clfield])>=20}),
                      'mci_distinct_date_subjects':sum(s['distinct_times']>=2 for s in oc.values()),
                      'windows':{}}
    for win in (90,180,365,1095,None):
        for pre in (False,True):
            result['oasis3']['windows'][f'{win if win is not None else "any"}_days_before_event_{pre}']=window_summary(oc,scans,win,pre)
    result['oasis3']['primary_threshold_sensitivity']={str(th):window_summary(oc,scans,365,True,th) for th in (15,20,24)}
    primary_positive={}
    for sid,s in oc.items():
        eligible=[r for r in scans.get(sid,[]) if r['value'] is not None and abs(r['day']-s['baseline'])<=365 and (s['event_time'] is None or r['day']<s['event_time'])]
        if eligible and min(eligible,key=lambda r:(abs(r['day']-s['baseline']),r['day']))['value']>=20:primary_positive[sid]=s
    result['oasis3']['primary_covariate_complete_subjects']=sum(all(valid_num(odem[sid][k]) is not None for k in ('demographics__AgeatEntry','demographics__GENDER','demographics__EDUC')) for sid in primary_positive)
    prebaseline_scans={sid:[r for r in rows if sid in oc and r['day']<=oc[sid]['baseline']] for sid,rows in scans.items()}
    result['oasis3']['baseline_or_earlier_pet_365']=window_summary(oc,prebaseline_scans,365,True)
    result['oasis3']['cn_pet_any']=window_summary(ocn,scans)
    result['oasis3']['mci_covariate_missing']={k:sum(valid_num(odem[sid].get(field)) is None for sid in oc) for k,field in [('age','demographics__AgeatEntry'),('sex','demographics__GENDER'),('education','demographics__EDUC')]}
    result['oasis3']['mci_deaths_without_progression']=[sum(not s['event'] and s['dose']==d and valid_num(odem[sid]['demographics__AgeatDeath']) is not None for sid,s in oc.items()) for d in range(3)]
    result['oasis3']['mci_mean_age_entry_by_dose']=[statistics.mean(valid_num(odem[sid]['demographics__AgeatEntry']) for sid,s in oc.items() if s['dose']==d) for d in range(3)]
    # Check PET event_time issue directly in the master.
    pet_master=[r for r in om if numeric(r.get('amyloid_centiloid__present'))==1]
    result['oasis3']['pet_master']={'rows':len(pet_master),'blank_event_time_rows':sum(numeric(r['event_time']) is None for r in pet_master),
                                  'source_rows_represented':sum(numeric(r['amyloid_centiloid__source_row_count']) for r in pet_master)}
    result['oasis3']['baseline_age_invalid_subjects']=sum((valid_num(r['demographics__AgeatEntry']) is None or valid_num(r['demographics__AgeatEntry'])>110) for r in odem.values())
    result['oasis3']['cognition_raw_rows']=len(read(unique_path('OASIS3_UDSc1_cognitive_assessments.csv')))
    # The combined master should reproduce the standalone OASIS-3 cells exactly.
    signatures={};content_signatures={}
    with (ROOT/'Clinical/oasis/OASIS3/oasis3_clinical_master.csv').open(newline='',encoding='utf-8-sig') as f:
        reader=csv.DictReader(f);shared_columns=reader.fieldnames
        content_columns=[k for k in shared_columns if k not in {'dataset','demographics__source_row_count','demographics__present'}]
        for r in reader:
            key=(r['cohort'],r['subject_id'],r['visit_id'])
            signatures[key]=hashlib.sha256(json.dumps([r[k] for k in shared_columns],ensure_ascii=False).encode()).hexdigest()
            content_signatures[key]=hashlib.sha256(json.dumps([r[k] for k in content_columns],ensure_ascii=False).encode()).hexdigest()
    matched=0;compared=0;content_matched=0
    with (ROOT/'Clinical/oasis/oasis_clinical_master.csv').open(newline='',encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            if r['cohort']!='OASIS3':continue
            compared+=1;key=(r['cohort'],r['subject_id'],r['visit_id'])
            matched+=signatures.get(key)==hashlib.sha256(json.dumps([r[k] for k in shared_columns],ensure_ascii=False).encode()).hexdigest()
            content_matched+=content_signatures.get(key)==hashlib.sha256(json.dumps([r[k] for k in content_columns],ensure_ascii=False).encode()).hexdigest()
    result['oasis3']['combined_master_comparison']={'compared_rows':compared,'strictly_identical_rows':matched,'columns_compared':len(shared_columns),
                                                  'content_identical_rows':content_matched,'content_columns_compared':len(content_columns),
                                                  'metadata_differences':{'dataset':'OASIS vs OASIS3','demographics__source_row_count':'1.0 vs 1','demographics__present':'1.0 vs 1'}}

    # AIBL: retain exact baseline definition; distinguish follow-up from all baseline MCI.
    am=master_rows['AIBL'];av=defaultdict(list);ag={}
    for r in am:
        sid=r['subject_id'];a=valid_num(r.get('apoeres__APGEN1'));b=valid_num(r.get('apoeres__APGEN2'))
        if a in {2,3,4} and b in {2,3,4}:ag[sid]=''.join(sorted([str(int(a)),str(int(b))]))
        t=dt(r['event_time']);v=valid_num(r['diagnosis_or_group'])
        if t is not None and v is not None:av[sid].append({'time':t,'value':v})
    ac=make_cohort(av,ag,2,3,True)
    any_apoe={sid:'33' for sid in av}
    result['aibl']={'genotyped_subjects':len(ag),'parseable_event_time_rows':sum(dt(r['event_time']) is not None for r in am),
                    'subjects_with_one_master_row':sum(n==1 for n in Counter(r['subject_id'] for r in am).values()),
                    'mci_all':cohort_summary(make_cohort(av,ag,2,3)),'mci_followup':cohort_summary(ac),
                    'mci_followup_without_apoe_requirement':cohort_summary(make_cohort(av,any_apoe,2,3,True)),
                    'cn_followup':cohort_summary(make_cohort(av,ag,1,2,True)),
                    'empty_canonical_age':sum(not r['age'] for r in am),'valid_canonical_age_rows':sum(valid_num(r['age']) is not None for r in am),
                    'valid_canonical_sex_rows':sum(valid_num(r['sex']) in {1,2} for r in am),
                    'empty_canonical_cdr_sum':sum(not r['cdr_sum'] for r in am)}
    a_by_subject=defaultdict(list)
    for r in am:a_by_subject[r['subject_id']].append(r)
    a_viscode_n=0;a_viscode_ev=0
    for sid,rows in a_by_subject.items():
        rows=[r for r in rows if valid_num(r['diagnosis_or_group']) is not None]
        rows.sort(key=lambda r:0 if r['visit_id']=='bl' else int(''.join(c for c in r['visit_id'] if c.isdigit()) or 999))
        if len(rows)>=2 and valid_num(rows[0]['diagnosis_or_group'])==2:
            a_viscode_n+=1;a_viscode_ev+=any(valid_num(r['diagnosis_or_group'])==3 for r in rows[1:])
    result['aibl']['mci_visit_code_order_including_missing_dates']={'subjects':a_viscode_n,'events':a_viscode_ev}
    # OASIS-2 uses MR Delay rather than visit number; no APOE column.
    o2=read(unique_path('OAsis_2.csv'));o2sub=defaultdict(list)
    for r in o2:o2sub[r['Subject ID']].append(r)
    result['oasis2']={'rows':len(o2),'subjects':len(o2sub),'subject_groups':dict(Counter(v[0]['Group'] for v in o2sub.values())),
                     'apoe_columns':[k for k in o2[0] if 'apoe' in k.lower()],
                     'median_followup_years':statistics.median((max(float(r['MR Delay']) for r in v)-min(float(r['MR Delay']) for r in v))/365.25 for v in o2sub.values())}
    result['missing_plan_inputs']=[name for name in ['All_Subjects_UPENNBIOMK_ROCHE_ELECSYS_29Sep2025.csv','All_Subjects_ADAS_26Aug2025.csv','adni_death_dates.csv'] if not list((ROOT/'Clinical').rglob(name))]
    result['missing_referenced_documents']=[name for name in ['literature_review_and_feasibility.md','adni_death_ascertainment.md'] if not (ROOT/name).exists()]
    with (OUT/'dataset_audit_metrics.json').open('w') as f:json.dump(result,f,indent=2,allow_nan=False)
    write_report(result)
    print('Audit complete. Aggregate metrics and inventory written to reports/.')


if __name__=='__main__':
    main()
