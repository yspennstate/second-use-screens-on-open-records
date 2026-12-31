"""Regions and eligibility rule fixed in PRESPEC.md. Standard library only."""
# gene: (chr, gene start, gene end), Ensembl GRCh37 REST lookup
GENES = {
    'HMGCR': ('5', 74632154, 74657929),
    'PCSK9': ('1', 55505221, 55530525),
    'NPC1L1': ('7', 44552134, 44580914),
    'LDLR': ('19', 11200038, 11244492),
}
FLANK = 100000
WINDOWS = {g: (c, s - FLANK, e + FLANK) for g, (c, s, e) in GENES.items()}
AUTOSOMES = [str(i) for i in range(1, 23)]
COMP = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}
BIN = 10000


def eligible(ref, alt, af, se):
    if ref not in COMP or alt not in COMP or ref == alt or not se > 0:
        return False
    if min(af, 1 - af) <= 0.01:
        return False
    if COMP[ref] == alt and 0.42 <= af <= 0.58:
        return False
    return True
