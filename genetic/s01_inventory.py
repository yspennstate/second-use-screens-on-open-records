"""Inventory of the two GWAS Catalog tables: files, columns, sample rows, row counts. Writes out/inventory.txt"""
import os, csv, io, zipfile, hashlib, sys, collections
csv.field_size_limit(10**9)
D = os.path.join(os.environ['MEDDATA'], 'gwas_catalog_tables')
os.makedirs('out', exist_ok=True)
log = open('out/inventory.txt', 'w')
def p(*a):
    print(*a); print(*a, file=log)

for f in sorted(os.listdir(D)):
    h = hashlib.sha256()
    with open(os.path.join(D, f), 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    p('file', f, 'bytes', os.path.getsize(os.path.join(D, f)), 'sha256', h.hexdigest())

def scan(fh, name):
    r = csv.reader(fh, delimiter='\t', quoting=csv.QUOTE_NONE)
    head = next(r)
    p('\n==', name, 'columns', len(head))
    n = 0; bad = 0; filled = collections.Counter(); first = []
    for row in r:
        n += 1
        if len(row) != len(head):
            bad += 1
        for k, v in zip(head, row):
            if v.strip():
                filled[k] += 1
        if n <= 2:
            first.append(row)
    p('data rows', n, 'rows with wrong field count', bad)
    for i, k in enumerate(head):
        p('  %-42s filled=%-8d e.g. %r' % (k, filled[k], [x[i][:90] for x in first if i < len(x)]))

z = zipfile.ZipFile(os.path.join(D, 'gwas-catalog-associations_ontology-annotated-full.zip'))
for i in z.infolist():
    p('zip member', i.filename, i.file_size)
for i in z.infolist():
    with z.open(i) as b:
        scan(io.TextIOWrapper(b, encoding='utf-8', errors='replace', newline=''), i.filename)
with open(os.path.join(D, 'gwas-catalog-studies-download-alternative-v1.0.2.1.tsv'), encoding='utf-8', errors='replace', newline='') as fh:
    scan(fh, 'studies')
