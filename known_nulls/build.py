"""Builds pairs.tsv, rejected.tsv, legend_reserve.tsv and checks. Rules: PRESPEC.md.
Exclusions found later by the literature audit are read from audit_exclusions.txt (outcome|exposure|reason)."""
import csv, os, random, collections

HERE = os.path.dirname(os.path.abspath(__file__))
P = lambda f: os.path.join(HERE, f)
DATE = '2026-12-31'
EPMC = 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:%s%%20AND%%20SRC:MED&format=json&resultType=core'
URL = {
    'OMOP': 'https://raw.githubusercontent.com/NellyRo/faers-drug-safety-signals/main/reports/reference_set_scores.csv',
    'EUADR': 'https://raw.githubusercontent.com/ChetanYarlagadda/pharmacovigilance-signals/main/reports/results/reference_pairs.csv',
    'HTN': 'https://raw.githubusercontent.com/OHDSI/Legend/master/inst/settings/NegativeControls.csv',
    'DEP': 'https://raw.githubusercontent.com/OHDSI/Legend/master/inst/settings/NegativeControls.csv',
    'T2DM': 'https://raw.githubusercontent.com/ohdsi-studies/LegendT2dm/master/inst/settings/NegativeControls.csv',
    'COPLAND': 'https://spiral.imperial.ac.uk/server/api/core/bitstreams/4b80029f-1d3a-4578-a7aa-d9959ea0a87c/content',
    'COMPASS': 'https://vbn.aau.dk/ws/files/331039338/Safety_of_Proton_Pump_Inhibitors_Based_on_a_Large_Multi_year_2019_Gastroen.pdf',
    'CTTCANCER': EPMC % 22276132, 'CTT2010': EPMC % 21067804, 'SELENIUM': EPMC % 29376219, 'OMEGA3CANCER': EPMC % 32114592,
    'OMEGA3CVD': EPMC % 32114706, 'BVIT': EPMC % 28816346, 'FOLIC': EPMC % 23352552, 'VITAL': EPMC % 30415629,
    'VITALFX': EPMC % 35939577, 'VITALDEP': EPMC % 32749491, 'PHSCANCER': EPMC % 19066368, 'PHSCVD': EPMC % 18997197,
    'PHSCAT': EPMC % 21060040, 'ALLHEART': EPMC % 36216006, 'MERLIN': EPMC % 17456819, 'TECOS': EPMC % 26052984,
    'CARMELINA': EPMC % 30418475, 'ACE': EPMC % 28917545, 'ORIGIN': EPMC % 22686416,
    'VITDMORT': EPMC % 24414552, 'SELECT': EPMC % 21990298, 'STOPNIDDM': EPMC % 12876091, 'HICKS': EPMC % 30355745,
    'GLP1SUD': 'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=TITLE:%22Glucagon-like%20peptide-1%20receptor%20agonists%20and%20risk%20of%20substance%20use%20disorders%22&format=json&resultType=core',
}
NAME = {
    'COPLAND': 'Copland 2021 Lancet Oncol (BP trialists IPD)', 'COMPASS': 'Moayyedi 2019 COMPASS (accepted manuscript)',
    'CTTCANCER': 'CTT 2012 PLoS One', 'CTT2010': 'CTT 2010 Lancet', 'SELENIUM': 'Cochrane selenium for cancer 2018',
    'OMEGA3CANCER': 'Hanson 2020 Br J Cancer', 'OMEGA3CVD': 'Cochrane omega-3 2020', 'BVIT': 'Cochrane homocysteine lowering 2017',
    'FOLIC': 'Vollset 2013 Lancet', 'VITAL': 'VITAL 2019 NEJM', 'VITALFX': 'VITAL fractures 2022 NEJM', 'VITALDEP': 'VITAL-DEP 2020 JAMA',
    'PHSCANCER': 'PHS II cancer 2009 JAMA', 'PHSCVD': 'PHS II CVD 2008 JAMA', 'PHSCAT': 'PHS II cataract 2010', 'ALLHEART': 'ALL-HEART 2022 Lancet',
    'MERLIN': 'MERLIN-TIMI 36 2007 JAMA', 'TECOS': 'TECOS 2015 NEJM', 'CARMELINA': 'CARMELINA 2019 JAMA', 'ACE': 'ACE 2017 Lancet D&E',
    'ORIGIN': 'ORIGIN 2012 NEJM',
}
TERMS = {
    'COPLAND': 'CC BY 4.0', 'COMPASS': 'CC BY-NC-ND 4.0; portal allows private study/research, no commercial use', 'CTTCANCER': 'CC BY',
    'OMEGA3CANCER': 'CC BY', 'ALLHEART': 'CC BY',
}
NO_LIC = 'no licence shown in the record opened; only the numerical result is cited'

OUT = {'ALI': 'acute liver injury', 'AKI': 'acute kidney injury', 'AMI': 'acute myocardial infarction', 'UGIB': 'upper GI bleeding'}

# ---------- rejections of listed pairs: (outcome, drug) -> (rule, reason, basis) ----------
J = 'my pharmacology judgement (conservative; no label page opened)'
REJ = {}
def rej(out, drugs, rule, why, basis=J):
    for d in drugs.split(';'):
        REJ[(out, d)] = (rule, why, basis)
A = OUT['ALI']
rej(A, 'gatifloxacin', 'X3', 'fluoroquinolone class liver injury; other fluoroquinolones are positives in the same set')
rej(A, 'griseofulvin', 'X3', 'known hepatotoxicity / hepatic contraindication')
rej(A, 'methenamine', 'X3', 'hepatic impairment contraindication')
rej(A, 'miconazole', 'X3', 'azole class liver injury; other azoles are positives in the same set')
rej(A, 'primidone', 'X3', 'enzyme-inducing anticonvulsant; hypersensitivity hepatitis')
rej(A, 'sitagliptin', 'X3', 'post-marketing liver enzyme rises')
rej(A, 'tinidazole', 'X3', 'nitroimidazole class liver injury')
rej(A, 'penicillin v', 'X3', 'penicillin class liver injury (amoxicillin is an EU-ADR positive)')
K = OUT['AKI']
rej(K, 'bromfenac', 'X3', 'NSAID class kidney injury')
rej(K, 'chlorambucil;dacarbazine', 'X3', 'cytotoxic; tumour lysis')
rej(K, 'clozapine', 'X3', 'interstitial nephritis reported')
rej(K, 'darunavir;nelfinavir', 'X3', 'HIV protease inhibitor crystal/stone injury')
rej(K, 'entecavir', 'X3', 'renal adverse effects; renally cleared')
rej(K, 'gatifloxacin', 'X3', 'fluoroquinolone class kidney injury')
rej(K, 'infliximab', 'X3', 'lupus-like nephritis')
rej(K, 'ketoconazole', 'X3', 'interaction raising calcineurin inhibitor nephrotoxicity')
rej(K, 'lactulose', 'X3', 'diarrhoea and dehydration')
rej(K, 'pancrelipase (amylase, lipase, protease)', 'X3', 'high-dose hyperuricaemia / hyperuricosuria')
rej(K, 'methenamine', 'X3', 'renal impairment contraindication')
rej(K, 'orlistat', 'X3', 'oxalate nephropathy')
rej(K, 'paromomycin', 'X3', 'aminoglycoside class nephrotoxicity')
rej(K, 'penicillin v', 'X3', 'penicillin class interstitial nephritis')
rej(K, 'sodium phosphate, monobasic', 'X3', 'acute phosphate nephropathy (also named as misclassified by Hauben 2016, search snippet)')
rej(K, 'tetrahydrocannabinol', 'X3', 'hyperemesis-related kidney injury')
rej(K, 'thiabendazole', 'X3', 'renal adverse effects')
rej(K, 'thiothixene;prochlorperazine', 'X3', 'antipsychotic class (neuroleptic malignant syndrome, rhabdomyolysis)')
rej(K, 'urea', 'X3', 'osmotic load and azotaemia')
rej(K, 'vitamin a', 'X3', 'excess causes hypercalcaemia')
rej(K, 'ergotamine', 'X3', 'vasospasm')
M = OUT['AMI']
rej(M, 'acarbose', 'X3', 'STOP-NIDDM reported fewer infarctions (HR 0.09, 0.01-0.72)', 'opened: ' + URL['STOPNIDDM'])
rej(M, 'bromfenac', 'X3', 'NSAID class infarction risk')
rej(M, 'chlorothiazide', 'X3', 'thiazides lower coronary events')
rej(M, 'didanosine', 'X2', 'cohort association with infarction (D:A:D)')
rej(M, 'flutamide', 'X3', 'androgen deprivation cardiovascular warnings')
rej(M, 'fluticasone', 'X3', 'corticosteroid class')
rej(M, 'methimazole', 'X3', 'changes thyroid state')
rej(M, 'nelfinavir;tipranavir;stavudine', 'X3', 'antiretroviral dyslipidaemia / cardiovascular effects')
rej(M, 'pemoline', 'X3', 'central stimulant')
rej(M, 'prochlorperazine;thiothixene', 'X3', 'antipsychotic cardiovascular risk')
rej(M, 'salmeterol', 'X3', 'beta-agonist cardiac effects')
rej(M, 'sulfasalazine', 'X3', 'anti-inflammatory antirheumatic may lower risk')
rej(M, 'tetrahydrocannabinol', 'X2', 'cannabinoid infarction reports (also named by Hauben 2016, search snippet)')
rej(M, 'vitamin a', 'X3', 'retinol plus beta-carotene raised cardiovascular deaths in a trial')
rej(M, 'gemfibrozil', 'X3', 'fibrate trial lowered infarction (VA-HIT)')
rej(M, 'regular insulin, human', 'X3', 'hypoglycaemia; indication strongly tied to infarction')
G = OUT['UGIB']
rej(G, 'bromfenac', 'X3', 'NSAID class bleeding')
rej(G, 'chlorambucil;dacarbazine;zidovudine', 'X3', 'marrow suppression with low platelets')
rej(G, 'cosyntropin', 'X3', 'raises corticosteroids (prednisolone is an EU-ADR positive)')
rej(G, 'ferrous gluconate', 'X3', 'black stools and gut irritation get coded as bleeding')
rej(G, 'miconazole;orlistat', 'X3', 'interaction raising warfarin effect')
rej(G, 'sucralfate', 'X3', 'used to treat and prevent ulcer (effect expected)')

FLAG = {
    (K, 'darbepoetin alfa'): 'indication is kidney disease: strong confounding', (K, 'imipramine'): 'anticholinergic urinary retention possible',
    (K, 'nortriptyline'): 'anticholinergic urinary retention possible', (M, 'valacyclovir'): 'treats zoster, which raises vascular risk',
    (G, 'epoetin alfa'): 'kidney disease raises bleeding risk (confounding)', ('cardiac valve fibrosis', 'furosemide'): 'given for valve disease symptoms (confounding)',
}

# ---------- trial rows rejected by a rule other than the CI rule ----------
TREJ = {
    ('thiazide diuretics', 'any cancer'): ('X3', 'hydrochlorothiazide labelling warns of non-melanoma skin cancer', 'from my knowledge; no label opened'),
    ('thiazide diuretics', 'skin cancer'): ('X3', 'hydrochlorothiazide labelling warns of non-melanoma skin cancer', 'from my knowledge; no label opened'),
    ('calcium channel blockers', 'any cancer'): ('X2', 'versus all other comparators HR 1.06 (1.01-1.11)', 'opened: ' + URL['COPLAND']),
    ('ACE inhibitors', 'lung cancer'): ('X2', 'cohort study HR 1.14 (1.01-1.29), proposed mechanism; contested', 'opened: ' + URL['HICKS']),
    ('statins (more intensive lowering and statin trials)', 'stroke death'): ('X4', 'fewer ischaemic but more haemorrhagic strokes: net null', 'from my knowledge'),
    ('long-chain omega-3', 'prostate cancer'): ('X2', 'earlier omega-3 prostate cancer signal; upper limit near 1.25', 'from my knowledge'),
    ('long-chain omega-3', 'all-cause death'): ('X3', 'coronary death reduced (RR 0.90, 0.81-1.00)', 'opened: ' + URL['OMEGA3CVD']),
    ('long-chain omega-3', 'stroke'): ('X4', 'antithrombotic effect could offset ischaemic against haemorrhagic stroke', 'from my knowledge'),
    ('vitamin D3', 'all-cause death'): ('X2', 'Cochrane: vitamin D3 lowered mortality RR 0.94 (0.91-0.98)', 'opened: ' + URL['VITDMORT']),
    ('vitamin E', 'prostate cancer'): ('X2', 'SELECT: HR 1.17 (99% CI 1.004-1.36)', 'opened: ' + URL['SELECT']),
    ('vitamin E', 'major cardiovascular events'): ('X4', 'haemorrhagic stroke raised (HR 1.74, 1.04-2.91) inside a null composite', 'opened: ' + URL['PHSCVD']),
    ('vitamin E', 'all-cause death'): ('X2', 'high-dose vitamin E linked to higher mortality in meta-analyses', 'from my knowledge'),
    ('pantoprazole', 'pneumonia'): ('X2', 'observational association and proposed microbiome mechanism; contested', 'opened: ' + URL['COMPASS']),
    ('pantoprazole', 'new diabetes'): ('X3', 'acid suppression may change glycaemia', 'from my knowledge'),
    ('sitagliptin', 'heart failure hospitalisation'): ('X3', 'heart failure warnings for other DPP-4 inhibitors', 'from my knowledge'),
    ('acarbose', 'cardiovascular composite'): ('X3', 'STOP-NIDDM reported fewer cardiovascular events (HR 0.51)', 'opened: ' + URL['STOPNIDDM']),
}
TFLAG = {
    ('pantoprazole', 'all-cause death'): 'observational studies report higher mortality; the trial does not (useful confounding test)',
    ('pantoprazole', 'coronary heart disease death'): 'lower limit exactly 0.80; overlaps the other death rows',
    ('ranolazine', 'all-cause death'): 'lower limit exactly 0.80; acute coronary syndrome patients only',
    ('beta blockers', 'cancer death'): 'randomised against active and inactive comparators',
    ('insulin glargine', 'any cancer'): 'comparator was standard care, not placebo',
    ('insulin glargine', 'MI, stroke or cardiovascular death'): 'comparator was standard care, not placebo',
    ('folic acid', 'any cancer'): 'upper limit 1.13; prostate subtype debated',
    ('vitamin C', 'all-cause death'): 'men physicians only',
}

# ---------- LEGEND: rejections and data-source recording (my crosswalk, unvalidated) ----------
LEXP = {
    'HTN': ('first-line antihypertensives (thiazide, ACE inhibitor, ARB, dihydropyridine and non-dihydropyridine calcium blocker)', 'LEGEND-HTN list'),
    'DEP': ('antidepressants (LEGEND depression exposures)', 'LEGEND depression list'),
    'T2DM': ('second-line glucose-lowering classes (SGLT2 inhibitor, GLP-1 agonist, DPP-4 inhibitor, sulfonylurea)', 'LEGEND-T2DM list'),
}
LREJ = {}
def lrej(lst, names, rule, why, basis=J):
    for n in names.split(';'):
        LREJ[(lst, n)] = (rule, why, basis)
lrej('HTN', 'Acid reflux', 'X3', 'calcium blockers relax the lower oesophageal sphincter')
lrej('HTN', 'Difficulty sleeping', 'X3', 'beta blockers disturb sleep')
lrej('HTN', 'Tear film insufficiency', 'X3', 'diuretics and beta blockers linked to dry eye')
lrej('HTN', 'Changes in skin texture;Senile hyperkeratosis', 'X3', 'thiazide photosensitivity and skin lesions')
lrej('DEP', 'Fracture of upper limb', 'X3', 'antidepressants linked to falls and fractures')
lrej('DEP', 'Irritable bowel syndrome;Mononeuropathy', 'X3', 'antidepressants are used to treat it')
lrej('DEP', 'Diabetic oculopathy;Hypoglycemic coma', 'X3', 'antidepressants affect glycaemia')
lrej('DEP', "Presbyopia;Sjogren's syndrome", 'X3', 'anticholinergic blurred vision and dry mouth can be miscoded')
SUD = 'Nicotine dependence;Opioid abuse;Opioid intoxication;Cannabis abuse;Cocaine abuse;Tobacco dependence syndrome;Toxic effect of tobacco and nicotine'
lrej('T2DM', SUD, 'X2', 'GLP-1 agonists associated with fewer substance use disorders (HR 0.75-0.86)', 'opened: ' + URL['GLP1SUD'])
lrej('T2DM', 'Cachexia;Effects of hunger;Kwashiorkor', 'X3', 'several of these classes change appetite and weight')
lrej('T2DM', 'Minimal cognitive impairment', 'X3', 'GLP-1 agonists under study for cognition')
lrej('T2DM', 'Feces contents abnormal;Passing flatus', 'X3', 'GLP-1 agonists change gut function')
lrej('T2DM', 'Difficulty sleeping', 'X3', 'SGLT2 inhibitor night-time urination')
# outcome -> (NHANES, NHIS)
REC = {
    'Impacted cerumen': ('yes', 'no'), 'Presbyopia': ('yes', 'no'), 'Regular astigmatism': ('yes', 'no'), 'Astigmatism': ('yes', 'no'),
    'Genital herpes simplex': ('yes', 'no'), 'Human papilloma virus infection': ('yes', 'no'), 'Viral hepatitis': ('yes', 'yes'),
    'Tobacco dependence syndrome': ('yes', 'yes'), 'Nicotine dependence': ('yes', 'yes'), 'Cannabis abuse': ('partial', 'no'),
    'Cocaine abuse': ('partial', 'no'), 'Opioid abuse': ('partial', 'no'), 'High risk sexual behavior': ('yes', 'partial'),
    'Tooth loss': ('yes', 'partial'), 'Macular drusen': ('yes', 'no'), 'Gallstone': ('yes', 'no'), 'Irregular periods': ('yes', 'no'),
    'Endometriosis': ('yes', 'no'), 'Noise effects on inner ear': ('partial', 'no'), 'Toxic effect of lead compound': ('yes', 'no'),
    'Benign paroxysmal positional vertigo': ('partial', 'no'),
}

def read_blocks(fn, n):
    for line in open(P(fn), encoding='utf-8'):
        line = line.rstrip('\n')
        if line and not line.startswith('#'):
            yield line.split('|', n - 1)

rows, rejected, reserve = [], [], []
def add(**k):
    rows.append(k)
def reject(exposure, outcome, source, url, rule, reason, basis):
    rejected.append(dict(exposure=exposure, outcome=outcome, source=source, url_opened=url, rule=rule, reason=reason, basis=basis))

PANC = {'amylases', 'endopeptidases', 'lipase'}
PANCN = 'pancrelipase (amylase, lipase, protease)'
positives = collections.defaultdict(set)   # outcome -> drugs
omop_neg, omop_neg_raw, n_count = [], collections.Counter(), collections.Counter()
for o, lab, drugs in read_blocks('src_omop_nellyro.txt', 3):
    for d in drugs.split(';'):
        n_count[('OMOP', o, lab)] += 1
        if lab == '1':
            positives[OUT[o]].add(d)
        else:
            omop_neg_raw[(o, PANCN if d in PANC else d)] += 1
            if d in PANC:
                d = PANCN
            if (OUT[o], d) not in omop_neg:
                omop_neg.append((OUT[o], d))
eu_neg = []
for o, lab, drugs in read_blocks('src_euadr.txt', 3):
    for d in drugs.split(';'):
        n_count[('EUADR', o, lab)] += 1
        if lab == '1':
            positives[o].add(d)
        else:
            eu_neg.append((o, d))

# second-read comparison for OMOP negatives
second = set()
for o, lab, drugs in read_blocks('src_omop_yarlagadda_neg.txt', 3):
    for d in drugs.split(';'):
        second.add((o, PANCN if d == 'pancrelipase' else d))
first = set(omop_neg_raw)
disagree = sorted(second - first) + sorted(first - second)

NHANES_R1 = {M: ('yes', 'yes')}
x1_hits = []
for setname, key, lst, src in (('OMOP', 'OMOP', omop_neg, 'OMOP reference set (Ryan 2013); rows with truth=0'),
                               ('EU-ADR', 'EUADR', eu_neg, 'EU-ADR reference set (Coloma 2013); rows with ground_truth=0')):
    for o, d in lst:
        if d in positives[o]:
            x1_hits.append((setname, o, d))
            reject(d, o, src, URL[key], 'X1', 'positive control for the same outcome in another opened set', 'script')
        elif (o, d) in REJ:
            reject(d, o, src, URL[key], *REJ[(o, d)])
        else:
            nh, ni = NHANES_R1.get(o, ('no', 'no'))
            why = 'Listed as a negative control for this outcome in a published reference set (no confidence interval of its own).'
            if (o, d) in FLAG:
                why += ' Caution: ' + FLAG[(o, d)] + '.'
            add(exposure=d, outcome=o, source=src, url_opened=URL[key],
                terms='set distributed in OHDSI MethodEvaluation (Apache-2.0); copy opened is in an MIT-licensed repository',
                why_null=why, authors='yes', tier='B', mortality='no', nhanes=nh, nhis=ni, faers='yes', flag=FLAG.get((o, d), ''), route='R1', key=key)

for f in read_blocks('src_trials.txt', 12):
    exp, out, meas, est, lo, hi, key, where, mort, nh, ni, fa = f
    est, lo, hi = float(est), float(lo), float(hi)
    src = '%s; %s' % (NAME[key], where)
    stat = '%s %.2f (95%% CI %.2f-%.2f)' % (meas, est, lo, hi)
    if lo < 0.80 or hi > 1.25:
        reject(exp, out, src, URL[key], 'X5', stat + ' is not wholly inside 0.80-1.25', 'script')
    elif lo > 1.0 or hi < 1.0:
        # added after the first run: an interval inside the window can still show a real effect (B vitamins and stroke)
        reject(exp, out, src, URL[key], 'X3', stat + ' excludes 1: the trial itself shows an effect', 'script')
    elif (exp, out) in TREJ:
        r, why, basis = TREJ[(exp, out)]
        reject(exp, out, src, URL[key], r, stat + '; ' + why, basis)
    else:
        why = 'Randomised evidence: %s, inside 0.80-1.25.' % stat
        if (exp, out) in TFLAG:
            why += ' Caution: ' + TFLAG[(exp, out)] + '.'
        add(exposure=exp, outcome=out, source=src, url_opened=URL[key], terms=TERMS.get(key, NO_LIC), why_null=why, authors='no',
            tier='A', mortality=mort, nhanes=nh, nhis=ni, faers=fa, flag=TFLAG.get((exp, out), ''), route='R2', key=key)

lcount = collections.Counter()
for lst, names in read_blocks('src_legend.txt', 2):
    seen = set()
    for n in names.split(';'):
        lcount[lst] += 1
        if n in seen:
            continue
        seen.add(n)
        exp, label = LEXP[lst]
        src = label + '; NegativeControls.csv'
        if (lst, n) in LREJ:
            reject(exp, n, src, URL[lst], *LREJ[(lst, n)])
            continue
        nh, ni = REC.get(n, ('no', 'no'))
        if nh == 'no' and ni == 'no':
            reserve.append(dict(exposure=exp, outcome=n, source=src, url_opened=URL[lst]))
            continue
        add(exposure=exp, outcome=n, source=src, url_opened=URL[lst], terms='Apache-2.0 (package DESCRIPTION)',
            why_null='Listed by the study as a negative control outcome for these drug groups (no confidence interval of its own).',
            authors='yes', tier='B', mortality='no', nhanes=nh, nhis=ni, faers='yes', flag='', route='R1', key=lst)

# audit exclusions (added after the literature audit)
if os.path.exists(P('audit_exclusions.txt')):
    for o, e, why, basis in read_blocks('audit_exclusions.txt', 4):
        hit = [r for r in rows if r['outcome'] == o and r['exposure'] == e]
        for r in hit:
            rows.remove(r)
            reject(e, o, r['source'], r['url_opened'], 'X2-audit', why, basis)
        assert hit, ('audit exclusion matched no row', o, e)

# cautions found by the audit searches (rows kept)
AFLAG = {
    ('benzocaine', K): 'one case report (methaemoglobinaemia) and a FAERS disproportionality signal',
    ('lactulose', M): 'one small cohort reports fewer cardiac events after infarction',
    ('sucralfate', A): 'a single published case report',
    ('allopurinol', 'all-cause death'): 'small kidney-disease trials had more deaths (from search summary, unverified)',
    ('allopurinol', 'MI, stroke or cardiovascular death'): 'small earlier trials pooled showed fewer events; the large trial does not',
    ('angiotensin receptor blockers', 'any cancer'): 'a 2010 trial meta-analysis reported RR 1.08 (1.01-1.15); larger individual data do not',
    ('folate and other B vitamins', 'myocardial infarction'): 'possible harm in a subgroup without food fortification',
    ('statins', 'cancer death'): 'observational studies often report lower cancer mortality in users (not searched here)',
    ('statins', 'any cancer'): 'observational studies report differences in cancer risk in users (not searched here)',
    ('thiazide diuretics', 'prostate cancer'): 'a cohort reports higher prostate cancer mortality with diuretics',
    ('ranolazine', 'cardiovascular death or MI'): 'a recent trial meta-analysis reports fewer infarctions (search summary; counts look doubtful)',
    ('linagliptin', 'kidney composite outcome'): 'pooled post hoc trial data reported lower kidney risk, and albuminuria progresses less',
    ('ACE inhibitors', 'colorectal cancer'): 'observational studies disagree in both directions',
    ('vitamin D3', 'any fracture'): 'one meta-analysis reports more hip fractures in treated women',
    ('beta blockers', 'any cancer'): 'an umbrella review was not fully readable; its abstract gives no incidence figure for beta blockers',
}
assert set(AFLAG) <= {(r['exposure'], r['outcome']) for r in rows}, set(AFLAG) - {(r['exposure'], r['outcome']) for r in rows}
for r in rows:
    extra = AFLAG.get((r['exposure'], r['outcome']))
    if extra:
        r['why_null'] += ' Audit caution: ' + extra + '.'

# tier A also if two different reference sets list the same pair
k2 = collections.defaultdict(set)
for r in rows:
    k2[(r['exposure'], r['outcome'])].add(r['key'])
for r in rows:
    if r['route'] == 'R1' and {'OMOP', 'EUADR'} <= k2[(r['exposure'], r['outcome'])]:
        r['tier'] = 'A'

# ---------- best 30 (ranking fixed in PRESPEC) ----------
COMMON = {'ACE inhibitors', 'angiotensin receptor blockers', 'beta blockers', 'calcium channel blockers', 'thiazide diuretics', 'statins',
          'statins (more intensive lowering and statin trials)', 'pantoprazole', 'allopurinol', 'vitamin D3', 'vitamin C', 'folate and other B vitamins',
          'folic acid', 'sitagliptin', 'long-chain omega-3', 'loratadine', 'fexofenadine', 'simvastatin', 'atorvastatin', 'amoxicillin', 'thyroxine'}
def score(r):
    use = sum(r[c] == 'yes' for c in ('mortality', 'nhanes', 'nhis', 'faers'))
    return (r['tier'] != 'A', -use, r['exposure'] not in COMMON, r['mortality'] != 'yes', r['outcome'], r['exposure'])
best, co, ce = [], collections.Counter(), collections.Counter()
for r in sorted(rows, key=score):
    if len(best) < 30 and co[r['outcome']] < 3 and ce[r['exposure']] < 3:
        best.append(r); co[r['outcome']] += 1; ce[r['exposure']] += 1
for r in rows:
    r['best30_rank'] = ''
for i, r in enumerate(best, 1):
    r['best30_rank'] = i

COLS = ['exposure', 'outcome', 'source', 'url_opened', 'terms', 'why_null', 'authors_call_it_negative_control', 'date_read',
        'route', 'tier', 'usable_mortality', 'usable_nhanes', 'usable_nhis', 'usable_faers', 'best30_rank']
def out_row(r):
    return [r['exposure'], r['outcome'], r['source'], r['url_opened'], r['terms'], r['why_null'], r['authors'], DATE, r['route'], r['tier'],
            r['mortality'], r['nhanes'], r['nhis'], r['faers'], r['best30_rank']]
def write(fn, cols, data):
    with open(P(fn), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerow(cols); w.writerows(data)
write('pairs.tsv', COLS, [out_row(r) for r in rows])
RC = ['exposure', 'outcome', 'source', 'url_opened', 'rule', 'reason', 'basis']
write('rejected.tsv', RC, [[x[c] for c in RC] for x in rejected])
write('legend_reserve.tsv', ['exposure', 'outcome', 'source', 'url_opened'], [[x[c] for c in ('exposure', 'outcome', 'source', 'url_opened')] for x in reserve])

# ---------- checks ----------
print('TRANSCRIPTION CHECK')
for k in sorted(n_count):
    print('  ', k, n_count[k])
print('  OMOP totals: positive %d, negative %d (OHDSI documentation: 165, 234)' % (
    sum(v for k, v in n_count.items() if k[0] == 'OMOP' and k[2] == '1'), sum(v for k, v in n_count.items() if k[0] == 'OMOP' and k[2] == '0')))
print('  EU-ADR totals: positive %d, negative %d (OHDSI documentation: 43, 50)' % (
    sum(v for k, v in n_count.items() if k[0] == 'EUADR' and k[2] == '1'), sum(v for k, v in n_count.items() if k[0] == 'EUADR' and k[2] == '0')))
print('  LEGEND rows', dict(lcount), '(file IDs imply HTN 76, DEP 52, T2DM 100)')
print('  OMOP negatives that differ between the two independent reads (after merging pancreatic enzymes):', len(disagree), disagree)
print('CHECK 1: admitted', len(rows), '; every row has url and reason:', all(r['url_opened'].startswith('http') and r['why_null'] for r in rows))
dups = [k for k, v in collections.Counter((r['exposure'], r['outcome']) for r in rows).items() if v > 1]
print('  duplicate (exposure, outcome) rows:', dups)
CLASSES = {'ACE inhibitors': 'captopril;enalaprilat;lisinopril;moexipril;quinapril;ramipril;trandolapril', 'angiotensin receptor blockers': 'candesartan;olmesartan medoxomil;telmisartan',
           'thiazide diuretics': 'chlorothiazide;hydrochlorothiazide', 'statins': 'atorvastatin;pravastatin;rosuvastatin;simvastatin', 'calcium channel blockers': 'amlodipine;nifedipine;diltiazem'}
FAM = {'myocardial infarction': M, 'acute myocardial infarction': M}
def members(e):
    return CLASSES[e].split(';') if e in CLASSES else [e]
left = [(r['exposure'], r['outcome']) for r in rows if any(d in positives.get(FAM.get(r['outcome'], r['outcome']), ()) for d in members(r['exposure']))]
print('CHECK 2: admitted pairs matching a positive control (class rows expanded to members):', left)
print('  X1 rejections made:', x1_hits)
pool = [(r['exposure'], FAM.get(r['outcome'], r['outcome'])) for r in rows if FAM.get(r['outcome'], r['outcome']) in positives]
rng = random.Random(20261231)
outs = [o for _, o in pool]
sims = []
for _ in range(10000):
    rng.shuffle(outs)
    sims.append(sum(any(d in positives[o] for d in members(e)) for (e, _), o in zip(pool, outs)))
print('CHECK 3 (placebo): pairs testable %d; observed collisions %d; shuffled mean %.2f, min %d, share of 10000 shuffles with 0 collisions %.4f' % (
    len(pool), sum(any(d in positives[o] for d in members(e)) for e, o in pool), sum(sims) / len(sims), min(sims), sims.count(0) / len(sims)))

print('COUNTS')
print('  admitted', len(rows), 'rejected', len(rejected), 'reserve', len(reserve))
print('  by route', dict(collections.Counter(r['route'] for r in rows)), 'by tier', dict(collections.Counter(r['tier'] for r in rows)))
print('  by source', dict(collections.Counter(r['key'] if r['route'] == 'R1' else 'trials' for r in rows)))
for c in ('mortality', 'nhanes', 'nhis', 'faers'):
    print('  usable_%s' % c, dict(collections.Counter(r[c] for r in rows)))
print('  called negative control by authors', dict(collections.Counter(r['authors'] for r in rows)))
print('  rejections by rule', dict(collections.Counter(x['rule'] for x in rejected)))
print('  distinct exposures', len({r['exposure'] for r in rows}), 'distinct outcomes', len({r['outcome'] for r in rows}))
print('  mortality rows:', [(r['exposure'][:28], r['outcome']) for r in rows if r['mortality'] == 'yes'])
for o in OUT.values():
    print('  R1 rows for', o, sum(r['outcome'] == o and r['route'] == 'R1' for r in rows))
print('BEST30')
for i, r in enumerate(best, 1):
    print('  %2d %s | %s | %s %s' % (i, r['exposure'], r['outcome'], r['tier'], r['key']))
sample = random.Random(20261231).sample(sorted((r['exposure'], r['outcome'], r['key']) for r in rows), 20)
print('AUDIT SAMPLE (seed 20261231)')
for s in sample:
    print('  ', ' | '.join(s))
