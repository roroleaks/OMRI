#!/usr/bin/env python3
"""NHANES Aug 2021-Aug 2023 anthropometric feasibility audit.
Downloads public CDC XPT files, merges by SEQN, and exports unweighted
cohort-flow, missingness, descriptive and correlation tables. No model is fitted.
"""
from pathlib import Path
import urllib.request
import pandas as pd
import numpy as np
import pyreadstat

BASE = 'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/'
OUT = Path('NHANES_2021_2023_feasibility')
DATA = OUT / 'xpt'
DATA.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)
FILES = ['BMX_L.xpt','DEMO_L.xpt','GHB_L.xpt','GLU_L.xpt','INS_L.xpt','HDL_L.xpt','TRIGLY_L.xpt']


def read_xpt(filename):
    path = DATA / filename
    if not path.exists():
        req = urllib.request.Request(BASE + filename, headers={'User-Agent':'Mozilla/5.0'})
        with urllib.request.urlopen(req, timeout=120) as response:
            path.write_bytes(response.read())
    # pyreadstat preserves exact SAS zeros. pandas.read_sas decodes some zero weights as
    # 5.397605346934028e-79, which made 216 zero-weight fasting records count as eligible
    # (audit defect D4: 2,962 instead of 2,746 HOMA-eligible participants).
    df, _ = pyreadstat.read_xport(str(path), encoding='latin1')
    if 'SEQN' not in df.columns or df.SEQN.duplicated().any():
        raise ValueError(f'Invalid or duplicate SEQN in {filename}')
    return df


def main():
    frames = {f[:-4]: read_xpt(f) for f in FILES}
    wanted = {
        'BMX_L':['SEQN','BMXWT','BMXHT','BMXWAIST','BMXHIP','BMXBMI'],
        'DEMO_L':['SEQN','RIDAGEYR','RIAGENDR','RIDEXPRG','WTMEC2YR','WTINT2YR','SDMVSTRA','SDMVPSU','RIDRETH3'],
        'GHB_L':['SEQN','LBXGH'],
        'GLU_L':['SEQN','LBXGLU','WTSAF2YR'],
        'INS_L':['SEQN','LBXIN'],
        'HDL_L':['SEQN','LBDHDD'],
        'TRIGLY_L':['SEQN','LBXTLG'],
    }
    merged, audit = None, []
    for name, cols in wanted.items():
        df = frames[name]
        found = [c for c in cols if c in df.columns]
        missing = [c for c in cols if c not in df.columns]
        audit.append((name, ';'.join(found), ';'.join(missing)))
        part = df[found].copy()
        merged = part if merged is None else merged.merge(part, on='SEQN', how='left', validate='one_to_one')
    if 'RIDAGEYR' not in merged:
        raise ValueError('RIDAGEYR unavailable')
    adults = merged.loc[merged.RIDAGEYR >= 18].copy()
    anthro = ['BMXWT','BMXHT','BMXWAIST','BMXHIP']
    absent = [c for c in anthro if c not in adults]
    if absent:
        raise ValueError(f'Required anthropometric fields missing: {absent}')
    adults['complete_four_measures'] = adults[anthro].notna().all(axis=1)
    adults['identified_pregnant'] = adults.RIDEXPRG.eq(1) if 'RIDEXPRG' in adults else False
    # Excludes positively identified pregnancies only; missing RIDEXPRG is NOT
    # interpreted as non-pregnancy (CDC reports this variable for females 20-44).
    cohort = adults.loc[adults.complete_four_measures & ~adults.identified_pregnant].copy()
    cohort['pregnancy_status_missing'] = cohort.RIDEXPRG.isna() if 'RIDEXPRG' in cohort else True
    cohort['height_m'] = cohort.BMXHT / 100
    cohort['BMI_calc'] = cohort.BMXWT / cohort.height_m**2
    cohort['WHtR'] = cohort.BMXWAIST / cohort.BMXHT
    cohort['WHR'] = cohort.BMXWAIST / cohort.BMXHIP
    for col, flag in [('LBXGH','has_HbA1c'),('LBXGLU','has_fasting_glucose'),('LBXIN','has_insulin'),('LBDHDD','has_HDL'),('LBXTLG','has_triglycerides')]:
        cohort[flag] = cohort[col].notna() if col in cohort else False
    cohort['has_glucose_insulin_pair'] = cohort.has_fasting_glucose & cohort.has_insulin
    cohort['has_positive_fasting_weight'] = cohort.WTSAF2YR.gt(0) if 'WTSAF2YR' in cohort else False
    cohort['eligible_HOMA_inputs_and_weight'] = cohort.has_glucose_insulin_pair & cohort.has_positive_fasting_weight
    if {'LBXGLU','LBXIN'}.issubset(cohort.columns):
        cohort['HOMA_IR'] = cohort.LBXGLU * cohort.LBXIN / 405
        cohort.loc[~cohort.eligible_HOMA_inputs_and_weight, 'HOMA_IR'] = np.nan

    flow = [
        ('All BMX_L records',len(frames['BMX_L'])),('All DEMO_L records',len(frames['DEMO_L'])),
        ('Merged records',len(merged)),('Adults age >=18',len(adults)),
        ('Adults with all four measures',int(adults.complete_four_measures.sum())),
        ('Adults identified pregnant',int(adults.identified_pregnant.sum())),
        ('Cohort: four measures, excluding identified pregnancies',len(cohort)),
        ('Cohort with HbA1c',int(cohort.has_HbA1c.sum())),
        ('Cohort with fasting glucose',int(cohort.has_fasting_glucose.sum())),
        ('Cohort with insulin',int(cohort.has_insulin.sum())),
        ('Cohort with glucose + insulin',int(cohort.has_glucose_insulin_pair.sum())),
        ('Cohort with glucose + insulin + fasting weight',int(cohort.eligible_HOMA_inputs_and_weight.sum())),
        ('Cohort with HDL',int(cohort.has_HDL.sum())),('Cohort with triglycerides',int(cohort.has_triglycerides.sum()))]
    pd.DataFrame(flow,columns=['stage','unweighted_n']).to_csv(OUT/'cohort_flow.csv',index=False)
    pd.DataFrame(audit,columns=['file','columns_found','columns_missing']).to_csv(OUT/'column_audit.csv',index=False)
    miss=[]
    for v in anthro+['RIDAGEYR','RIAGENDR','WTMEC2YR','SDMVSTRA','SDMVPSU','LBXGH','LBXGLU','LBXIN','LBDHDD','LBXTLG']:
        if v in adults:
            miss.append({'variable':v,'adult_n':len(adults),'missing_n':int(adults[v].isna().sum()),'missing_percent':100*adults[v].isna().mean()})
    pd.DataFrame(miss).to_csv(OUT/'adult_missingness.csv',index=False)
    summary_vars=anthro+['RIDAGEYR','BMI_calc','WHtR','WHR']
    cohort[summary_vars].describe(percentiles=[.01,.05,.25,.5,.75,.95,.99]).T.to_csv(OUT/'cohort_descriptives_unweighted.csv')
    cohort[summary_vars].corr(method='spearman').to_csv(OUT/'spearman_correlations_unweighted.csv')
    cohort.to_csv(OUT/'anthropometric_cohort.csv',index=False)
    (OUT/'READ_ME.txt').write_text('''NHANES August 2021-August 2023 feasibility audit.\nAll counts, summaries and correlations are UNWEIGHTED; they are not population estimates.\nFor MEC analyses use WTMEC2YR with SDMVSTRA and SDMVPSU. For eligible fasting subsample analyses use WTSAF2YR with the design variables. RIDAGEYR is top-coded at 80. RIDEXPRG is publicly reported for females aged 20-44; missing pregnancy status does not prove non-pregnancy. This script excludes identified pregnancies only. HOMA-IR = fasting glucose (mg/dL) x fasting insulin (uU/mL) / 405; it is a surrogate, not a clamp measure. No allometric coefficients or composite score are estimated. Read CDC codebooks and analytic guidance before inferential analysis.\n''',encoding='utf-8')
    print('Audit complete. Outputs:',OUT.resolve())
    print(pd.DataFrame(flow,columns=['stage','unweighted_n']).to_string(index=False))

if __name__ == '__main__':
    main()
