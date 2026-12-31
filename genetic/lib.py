"""Shared reading, trait-category, ancestry and name-normalisation rules."""
import os, csv, io, re, zipfile
csv.field_size_limit(10**9)
D = os.path.join(os.environ['MEDDATA'], 'gwas_catalog_tables')
ASSOC = os.path.join(D, 'gwas-catalog-associations_ontology-annotated-full.zip')
STUD = os.path.join(D, 'gwas-catalog-studies-download-alternative-v1.0.2.1.tsv')

def studies():
    with open(STUD, encoding='utf-8', errors='replace', newline='') as fh:
        yield from csv.DictReader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)

def assoc_rows():
    """header, then one list per row"""
    z = zipfile.ZipFile(ASSOC)
    with z.open(z.infolist()[0]) as b:
        yield from csv.reader(io.TextIOWrapper(b, encoding='utf-8', errors='replace', newline=''),
                              delimiter='\t', quoting=csv.QUOTE_NONE)

# ---------------------------------------------------------------- categories
def R(s): return re.compile(s)
DRUG = R(r'\bresponse to\b|\bin response to\b|\bdose measurement|drug dose|toxicity|adverse (effect|response|event)|drug-induced|-induced (liver|hearing|peripheral|agranulocytosis|myopathy|qt)|chemotherapy')
# molecular: matched on one mapped term at a time
MICRO = R(r'\bmicrobio|\bmicrobial')
ANTIBODY = R(r'seropositivity|antibody|antibodies|\bigg\b|\biga\b|\bigm\b|immunoglobulin(?![- ](super|like|domain))|seroconversion|serostatus')
METAB = R(r'metabolite|lipid|cholester|triglycer|\b[hlv]?ldl\b|\bhdl\b|\bvldl\b|\bidl\b|lipoprotein(?!.*receptor)|apolipoprotein [ab]\b|fatty acid|'
          r'phosphatidyl|sphingo|ceramide|carnitine|glycer(o|ide|ol)|choline|ethanolamine|inositol|\bamino acid|glutam|glycine|serine measurement|alanine measurement|'
          r'leucine|valine|proline|tyrosine measurement|phenylalanine|tryptophan|histidine|arginine measurement|methionine|cysteine|creatin|urate|uric acid|urea\b|glucose|'
          r'hba1c|bilirubin|vitamin|\bacid\b|\w+ate measurement|\w+ate\b.*(ratio|\d+:\d+)|\d+:\d+|\bx-\d{4,}|sulfate|glucuronid|eicosanoid|n-glycan|\bratio\b.*(lipid|particle)|'
          r'selenium|calcium measurement|magnesium|phosphate measurement|sodium measurement|potassium measurement|\biron\b|ferritin|transferrin saturation|'
          r'blood (metal|nickel|lead|copper|zinc)|amount of [a-z ]*(lead|copper|zinc|mercury|cadmium|praseodymium)\b|unsaturation|particle size|\b\w*(steroid|testosterone|cortisol|cortisone|estradiol|hormone measurement)\b|\w+(ose|amine|idine|osine|onine|ine) (measurement|amount)\b')
PROT = R(r'protein|interleukin|receptor|\bkinase\b|antigen|chemokine|cytokine|enzyme|factor\b|\(human\)|\bcd\d+|ase (measurement|amount)\b|globulin|albumin|'
         r'gamma-glutamyl|c-reactive|adiponectin|leptin|cystatin|insulin-like|peptide|transferrin|lectin|\bin blood\b|in blood serum|in blood plasma|in cerebrospinal fluid|'
         r'serum [a-z0-9 -]+ amount|level of [a-z0-9 -]+ in|cerebrospinal fluid composition')
BRAIN = R(r'neuroimaging|brain|cortical|cortex\b|white matter|gr[ae]y matter|hippocamp|amygdala|putamen|thalam|caudate|cerebell(um|ar)|ventricle volume|subcortical|diffusiv|anisotropy|diffusion tensor|intracranial volume|accumbens|pallidum|sulcal|sulcus|gyrus|mri of the brain|electroencephalogra|\beeg\b|neurite')
OTHERIMG = R(r'glomerular filtration|lung function|vital capacity|expiratory|\bfev|intraocular pressure|refractive error measurement|axial length|retinal (layer|vessel|thickness|nerve)|optic (disc|cup)|macular thickness|corneal|magnetic resonance imaging|imaging measurement|x-ray absorptiometry|radiograph|liver fat|fat pad|organ volume|liver volume|kidney volume|spleen|pancreas volume|aort\w* (diameter|area|distensib)|carotid intima|ultrasound|optical coherence')
BODY = R(r'body (mass|height|weight|fat|size|shape|composition|surface)|\bbmi\b|waist|\bhip\b.*(ratio|circumf|size|geometry)|hip circumference|lean (body )?mass|fat[- ]free mass|fat mass|adiposity|birth ?weight|birth length|head circumference|'
         r'height|facial|face |morpholog|hair (colou?r|shape)|eye colou?r|skin pigment|pigmentation|obesity-related|grip strength|bone (mineral )?(density|amount)|bone tissue density|heel bone|bone area|tooth|dental measurement|menarche|menopause|puberta?l?|anthropometr|limb|adipose|visceral')
BLOOD = R(r'(leukocyte|lymphocyte|neutrophil|monocyte|eosinophil|basophil|platelet|erythrocyte|reticulocyte|granulocyte|myeloid|blood cell|red cell|white cell|t cell|b cell|nk cell)\w* ?(count|quantity|volume|percentage|measurement|distribution|attribute|amount|frequency)|'
          r'hemoglobin|hematocrit|mean corpuscular|red cell distribution|platelet|erythrocyte|leukocyte|lymphocyte|monocyte|neutrophil|eosinophil|basophil|reticulocyte|immature|telomere|immune (cell|system) measurement|coagulation|fibrinogen|von willebrand|d dimer|prothrombin|thromboplastin|blood measurement|hematological')
CARDM = R(r'blood pressure|pulse pressure|arterial pressure|heart rate|electrocardiogra|\bqt\b|\bqrs\b|\bpr (interval|segment)|interval$|cardiac (function|output)|ejection fraction|stroke volume|ventric\w+ (mass|volume|function|ejection|mean|end)|atrial (volume|function)|myocardial (strain|mass)|cardiovascular measurement|pulse wave|arterial stiffness|heart shape|cardiac measurement|vascular measurement|diameter|aortic')
BEHAV = R(r'smok|alcohol (drink|consum)|coffee|tea consumption|diet|consumption|intake|food|physical activity|exercise|sedentary|sleep (duration|trait|efficiency|measurement|quality)|chronotype|snoring|insomnia measurement|napping|educational|intelligence|cogniti|reasoning|memory|reaction time|processing speed|executive function|personality|neuroticism|wellbeing|well-being|worry|mood instability|risk-taking|loneliness|social|employment|income|socioeconomic|behavio|sexual|number of (children|sexual)|handedness|taste|liking|preference|perception|symptom measurement|emotion|temperament|household|place of residence|school|mathemati|reading|language|musical')
# disease-like term
DIS = R(r'disease|disorder|syndrome|cancer|carcinoma|neoplas|tumou?r|lymphoma|leuka?emia|melanoma|sarcoma|glioma|myeloma|adenoma|mesothelioma|blastoma|itis\b|osis\b|emia\b|pathy\b|oma\b|infection|infectious|injury|fracture|failure|deficiency|insufficiency|dystrophy|atrophy|malformation|anomaly|abnormality|hernia|stroke|infarction|fibrillation|thrombo|embolism|aneurysm|hypertension|hypotension|diabetes|obesity|gout|asthma|migraine|epilepsy|dementia|schizophrenia|autism|anorexia|bulimia|depress|anxiety|psoriasis|eczema|acne|cataract|glaucoma|myopia|hyperopia|astigmatism|hearing loss|tinnitus|pain\b|ulcer|calcul|stones?\b|abscess|sepsis|pneumonia|malaria|tuberculosis|hiv|hepatitis|influenza|covid|sars|anaemia|anemia|preeclampsia|eclampsia|endometriosis|infertility|miscarriage|preterm|allerg|lupus|vitiligo|alopecia|scoliosis|palsy|neuralgia|hemorrh|haemorrh|polyp|cyst\b|prolapse|obstruction|stenosis|block\b|tachycardia|bradycardia|arrhythmi|apnea|hyperplasia|hypertrophy|edema|oedema|ischemi|occlusion|dislocation|sprain|death|mortality|longevity|dysfunction|impairment|incontinence|constipation|diarr|nausea|vomiting|fever|cough|dyspnea|fatigue|frailty|delirium|seizure|tremor|vertigo|dizziness|rash|pruritus|wart|leprosy|leishmaniasis|candidiasis|herpes|measles|mumps|otitis|sinus|caries|periodont|dependence|abuse|addiction|suicid|self-harm|phenylketonuria|malacia|displacement')
AREAS = [  # first match wins
 ('Cancer', r'cancer|carcinoma|neoplas|tumou?r|lymphoma|leuka?emia|melanoma|sarcoma|glioma|myeloma|adenoma|mesothelioma|blastoma|malignan|metasta|myelodysplas|myeloproliferat|polycythemia vera|thrombocythemia|myelofibrosis|clonal hematopoiesis'),
 ('Infectious', r'infection|infectious|covid|sars|malaria|tuberculosis|hiv\b|human immunodeficiency|hepatitis [a-e]\b|influenza|sepsis|leprosy|leishmaniasis|candidiasis|herpes|measles|mumps|bacter|viral|virus|abscess|pneumonia|septic|meningococc|trypanosom|dengue|helminth|parasit|zoster|chickenpox|scarlet fever|tonsillitis|cellulitis|osteomyelitis|mycos'),
 ('Psychiatric', r'schizo|bipolar|depress|anxiety|autism|attention deficit|anorexia|bulimia|eating disorder|obsessive|tourette|post-traumatic|stress disorder|psychiatric|\bmental|psychosis|psychotic|dependence|abuse|addiction|use disorder|suicid|self-harm|panic|phobi|insomnia|mood|gambling|alcoholism|dyslexia|neurodevelopment|developmental (delay|disabilit)|intellectual disability|personality disorder|conduct disorder'),
 ('Neurological', r'alzheimer|parkinson|dementia|epilepsy|seizure|migraine|headache|stroke|cerebr|amyotrophic|neuron|neuropath|neuralgia|huntington|ataxia|palsy|dystonia|tremor|sleep|narcolepsy|restless legs|neuro|brain (injury|disease)|hippocamp|frontotemporal|creutzfeldt|prion|lewy|supranuclear|myasthenia|meningi|encephal|spinal cord|delirium|vertigo|dizziness|nerve|carpal tunnel|sciatica'),
 ('Cardiovascular', r'coronary|myocardi|heart|cardi|atrial|ventric|hypertens|hypotension|thrombo|embolism|aneurysm|aort|arter|vascular|venous|varicose|vein|atheroscler|angina|ischemi|fibrillation|bundle branch|atrioventricular|tachycardia|bradycardia|arrhythmi|qt syndrome|sick sinus|brugada|valve|hemorrhoid|raynaud|intracranial hemorrhage|peripheral arter|preeclampsia'),
 ('Metabolic and endocrine', r'diabet|obes|thyro|goit|graves|hashimoto|gout|hyperuric|cholesterol|lipid|lipid(a|a)emia|metabolic|metabolism|glyc(a|a)emi|glucose|insulin|adrenal|pituitar|endocrine|vitamin|amyloidosis|hemochromatosis|wilson|parathyroid|gigant|growth hormone|overweight|polycystic ovary'),
 ('Immune and inflammatory', r'rheumatoid|lupus|crohn|ulcerative colitis|inflammatory bowel|psoria|multiple sclerosis|autoimmun|immune|immunodefic|allerg|atopic|anaphyla|urticaria|sarcoid|vasculitis|kawasaki|behcet|celiac|coeliac|ankylosing|spondyloarthritis|sjogren|scleroderma|systemic sclerosis|giant cell arteritis|vitiligo|alopecia areata|myositis|dermatomyositis|henoch|juvenile idiopathic arthritis|cholangitis'),
 ('Respiratory', r'asthma|pulmonary|lung|respirat|bronch|emphysema|copd|apnea|pneumothorax|nasal|rhinitis|sinus|pharyn|laryn|pleura|dyspnea|cough|phlegm|interstitial (lung|pneumonia|emphysema)|snoring'),
 ('Digestive and liver', r'\bliver|hepat|cirrhosis|cholesta|cholecyst|gallbladder|gallstone|cholelith|biliary|pancrea|gastr|intestin|bowel|colon|colitis|rectal|\banal\b|anorectal|esophag|oesophag|reflux|barrett|ulcer|hernia|appendic|diverticul|constipation|diarr|nausea|vomiting|digestive|\boral\b|dental|caries|periodont|tooth|mouth|salivary|sialaden|peritonitis|duoden|mucositis|haemorrhoid'),
 ('Kidney and urogenital', r'kidney|renal|nephr|\burin|urolith|bladder|urethr|ureter|prostat|testic|penile|erectile|hydrocele|phimosis|male genital|cystitis|glomerul|proteinuria|albuminuria'),
 ('Reproductive and pregnancy', r'pregnan|preterm|miscarriage|abortion|placent|gestational|birth|labou?r|delivery|endometri|ovar|\buter|leiomyoma|fibroid|menstru|menorrh|menopaus|infertil|azoosperm|vagin|cervi(x|cal dysplasia)|breast|mastitis|female (genital|reproductive)|newborn|perinatal|neonatal|sperm'),
 ('Musculoskeletal', r'arthr|osteo|bone|fracture|spine|spinal|spondyl|vertebr|\bdisc\b|\bdisk\b|scoliosis|back pain|muscul|muscle|tendon|enthesop|soft tissue|joint|knee|shoulder|\bhip\b|foot|bursitis|fascii|dupuytren|fibromyalgia|synovi|cartilage|sarcopenia|clubfoot|dislocation|sprain|chondro'),
 ('Skin', r'skin|derma|eczema|acne|rosacea|keratosis|alopecia|baldness|hair|nail|wart|pruritus|rash|cutaneous|sebor|hidradenitis|keloid|sunburn|freckl'),
 ('Eye and ear', r'eye|ocular|retin|macula|cataract|glaucoma|myopia|hyperopia|astigmatism|refracti|cornea|keratoconus|vitreous|conjunctiv|strabismus|uveitis|optic|vision|blind|hearing|\bears?\b|otitis|tinnitus|otoscler|deaf|meniere|lacrimal|dacryo'),
 ('Blood disorders', r'an(a)?emia|anaemia|hemophil|thalass|sickle|neutropenia|thrombocytopenia|agranulocytosis|coagulation defect|bleeding|purpura|blood disease|hematologic|monoclonal gammopathy'),
]
AREAS = [(a, re.compile(x)) for a, x in AREAS]
DISEASE_AREAS = [a for a, _ in AREAS]
OTHER_DIS = 'Other disease or symptom'
EXPOSURE = R(r'(interaction|status|exposure) measurement$|age at assessment|^sex\b|alcohol drinking')

def term_category(t, uri=''):
    """(rank, category) for one mapped term; lower rank wins within a study"""
    t = t.strip().lower()
    if DRUG.search(t): return (0, 'Drug response')
    if EXPOSURE.search(t): return (8, 'Behaviour, cognition and lifestyle' if BEHAV.search(t) else 'Other measurement or trait')
    measure = bool(re.search(r'measurement|amount|attribute|\btrait\b|\bcount\b|volume|quantity|percentage|\bratio\b|thickness|density|\brate\b|level|concentration|pressure|seropositivity', t))
    disease = bool(DIS.search(t)) or '/MONDO_' in uri
    if MICRO.search(t): return (1, 'Microbiome')
    if re.search(r'\bprotein\b|\(human\)', t) and not re.search(r'lipoprotein|c-reactive', t) and (measure or not disease): return (1, 'Protein measurement')
    if ANTIBODY.search(t) and (measure or not disease): return (1, 'Antibody and serology')
    if BRAIN.search(t) and (measure or not disease): return (2, 'Brain imaging and physiology')
    if (CARDM.search(t) and (measure or not disease)): return (3, 'Cardiovascular measurement')
    if OTHERIMG.search(t) and (measure or not disease): return (3, 'Organ function and other imaging')
    if BLOOD.search(t) and not disease: return (3, 'Blood cell and coagulation measurement')
    if measure and (' protein amount ratio' in t): return (1, 'Protein measurement')
    if METAB.search(t) and (measure or not disease):
        if re.search(r'protein(?! amount ratio)|receptor|kinase|ase\b.*\(human\)|\(human\)', t) and not re.search(r'lipoprotein|cholester|\d+:\d+', t):
            return (1, 'Protein measurement')
        return (1, 'Metabolite and lipid measurement')
    if BODY.search(t) and not disease and not re.search(r'protein|receptor', t): return (4, 'Body size, shape and development')
    if PROT.search(t) and (measure or not disease): return (1, 'Protein measurement')
    if BEHAV.search(t) and (measure or not disease): return (6, 'Behaviour, cognition and lifestyle')
    if disease and not measure:
        for a, x in AREAS:
            if x.search(t): return (5, a)
        return (5, OTHER_DIS)
    if not measure and ('/HP_' in uri or '/MONDO_' in uri):  # clinical phenotype without a disease-like word
        for a, x in AREAS:
            if x.search(t): return (5, a)
        return (5, OTHER_DIS)
    if not measure:
        for a, x in AREAS:  # names such as "Back pain" already pass DIS; this catches rarer disease names
            if x.search(t) and '/EFO_' not in uri and '/OBA_' not in uri: return (5, a)
    return (9, 'Other measurement or trait')

def category(mapped, uris, reported='', title=''):
    mapped = mapped.strip()
    if not mapped:
        mapped, uris = reported, ''
    if re.search(r'\bresponse to\b', reported.lower()):
        return 'Drug response'
    parts = [x for x in mapped.split(', ') if x]
    u = [x.strip() for x in uris.split(',')]
    if len(u) != len(parts): u = [''] * len(parts)
    cs = [term_category(t, x) for t, x in zip(parts, u)]
    c = min(cs, key=lambda c: c[0])[1] if cs else 'Other measurement or trait'
    if c == 'Other measurement or trait' and re.search(r'measurement|amount|level', mapped.lower() + ' ' + reported.lower()):
        ti = title.lower()  # molecule names with no tell-tale word: the study title decides
        if re.search(r'proteo|protein|pqtl', ti): return 'Protein measurement'
        if re.search(r'metabolo|metabolite|lipidom|metabolic (trait|phenotype)', ti): return 'Metabolite and lipid measurement'
    return c

# ---------------------------------------------------------------- ancestry
NONEUR = R(r'african|asian|chinese|japanese|korean|hispanic|latin|indian|pakistani|bangladeshi|qatari|middle east|north african|persian|arab|native|pacific|hawaiian|tibetan|taiwanese|malay|admixed|black\b|thai|mexican|inuit|turkish|iranian|india|oceanian|aboriginal|australian aborig|filipino|vietnamese|mongolian|uyghur|kazakh|gambian|kenyan|ugandan|tanzanian|malawian|ghanaian|nigerian|ethiopian|moroccan|egyptian|lebanese|israeli arab|saudi|emirati|samoan|polynesian|micronesian|seychell|mauritian|surinam|caribbean|brazil|chilean|peruvian|colombian|puerto|sorbian_never|jordan|kuwait|omani|sri lankan|sinhal|nepal|burmese|indonesian|singaporean|zulu|bantu|xhosa|yoruba|maasai|pima|plains|cree\b|amerindian|mestizo|tamil|sikh|punjabi|gujarati|bengali|cape verd|khoe|san\b|central and south american|malagasy|iraqi|afghan|curacao')
EUR = R(r'european|british|white|caucasian|finnish|icelandic|shetland|orkney|sardinian|german|french|danish|greek|irish|scottish|ashkenazi|amish|dutch|swedish|norwegian|italian|spanish|estonian|korculan|split|vis\b|hutterite|framingham|mylopotamos|pomak|val borbera|carlantino|cilento|erasmus|friuli|talana|silk road|old order|mennonite|swiss|austrian|polish|russian|sorb|belgian|portuguese|croatian|czech|hungarian|basque|scandinavian|iberian|orcadian|bristish|utah|saguenay|quebec|martin islands|founder/genetic isolate')

def segment_group(s):
    s = re.sub(r'\([^)]*\)', ' ', s.lower())
    s = s.replace('non-finnish', '').replace('non-hispanic white', 'white')
    if 'non-european' in s or 'non-white' in s or 'non european' in s: return 'N'
    if 'british central/south asian' in s: return 'N'
    s2 = s.replace('british african', 'african').replace('british bangladeshi or british pakistani', 'pakistani').replace('british east asian', 'asian').replace('british south asian', 'asian')
    n = bool(NONEUR.search(s2))
    s3 = s2
    e = bool(EUR.search(s3))
    other = bool(re.search(r'\bother\b|unknown|multi-?ancestry|trans-ethnic|mixed|multiple', s))
    if e and (n or other): return 'M'
    if n: return 'N'
    if e: return 'E'
    return 'U'

def ancestry(text):
    """[(count or 0, group)] for each segment of a sample-size string"""
    t = re.sub(r'\([^)]*\)', ' ', text or '')
    segs = [s for s in re.split(r',\s+(?=(?:up to |upto )?\d[\d,]*\s)|;\s*', t, flags=re.I) if s.strip() and s.strip().upper() not in ('NA', 'NR')]
    out = []
    for s in segs:
        m = re.match(r'\s*(?:up to |upto |approximately |~)?(\d[\d,]*)', s, re.I)
        out.append((int(m.group(1).replace(',', '')) if m else 0, segment_group(s)))
    return out

def study_ancestry(text):
    g = {x for _, x in ancestry(text)}
    if not g or g == {'U'}: return 'Not stated'
    if 'M' in g or ('E' in g and 'N' in g): return 'European and non-European (or other) together'
    if 'U' in g: return 'Partly not stated'
    return 'European only' if g == {'E'} else 'Non-European only'

# ---------------------------------------------------------------- names
def norm_punct(s):
    s = s.casefold().replace('’', "'").replace("'s ", ' ').replace("'", '')
    s = re.sub(r'(?<!\d)[.,;](?!\d)|[.,;]$', ' ', s)
    return ' '.join(s.split())

def norm_order(s):
    return ' '.join(sorted(norm_punct(s).split()))
