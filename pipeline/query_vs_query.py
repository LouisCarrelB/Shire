"""Merge deux MSA via leur séquence query (ancre), sans ré-aligner.
Préserve l'alignement interne de chaque MSA ; NW BLOSUM62 seulement entre les 2 queries."""
from Bio.Align import PairwiseAligner, substitution_matrices
BLOSUM62 = substitution_matrices.load("BLOSUM62")

def find_query(records, query_id):
    for r in records:
        if r.id == query_id or r.id.startswith(query_id): return r
    return None

def parse_units(qaln):
    lead=[]; units=[]; cur=None
    for col,ch in enumerate(qaln):
        if ch != '-':
            if cur is not None: units.append(cur)
            cur={'residue':ch.upper(),'match_col':col,'insert_cols':[]}
        else:
            (cur['insert_cols'] if cur is not None else lead).append(col)
    if cur is not None: units.append(cur)
    return lead, units

def global_align(s1,s2):
    # NW VRAIMENT global : end-gaps pénalisés comme les gaps internes
    # (les end-gaps libres décalaient le flanc partagé -> ancres hors registre).
    a=PairwiseAligner(); a.substitution_matrix=BLOSUM62
    a.open_gap_score=-11; a.extend_gap_score=-1
    a.end_open_gap_score=-11; a.end_extend_gap_score=-1
    return a.align(s1,s2)[0]

def build_ops(aln, n1, n2):
    """Utilise aln.aligned (blocs de coordonnées) pour produire les ops."""
    b1,b2=aln.aligned
    ops=[]; i=j=0
    for (s1,e1),(s2,e2) in zip(b1,b2):
        while i<s1: ops.append((i,None)); i+=1
        while j<s2: ops.append((None,j)); j+=1
        for k in range(e1-s1): ops.append((s1+k,s2+k))
        i=e1; j=e2
    while i<n1: ops.append((i,None)); i+=1
    while j<n2: ops.append((None,j)); j+=1
    return ops

def merge_query(lead1,units1,lead2,units2,ops):
    plan=[]
    for c in lead1: plan.append((c,None))
    for c in lead2: plan.append((None,c))
    for a,b in ops:
        if a is not None and b is not None:
            u1,u2=units1[a],units2[b]
            plan.append((u1['match_col'],u2['match_col']))
            for c in u1['insert_cols']: plan.append((c,None))
            for c in u2['insert_cols']: plan.append((None,c))
        elif a is not None:
            u1=units1[a]; plan.append((u1['match_col'],None))
            for c in u1['insert_cols']: plan.append((c,None))
        else:
            u2=units2[b]; plan.append((None,u2['match_col']))
            for c in u2['insert_cols']: plan.append((None,c))
    return plan

def apply_plan(records, plan, side):
    out=[]
    for r in records:
        s=str(r.seq); cols=[]
        for c1,c2 in plan:
            c=c1 if side==0 else c2
            cols.append(s[c] if c is not None else '-')
        out.append((r.id,"".join(cols)))
    return out

def query_vs_query(msa_can, msa_alt, query_can_id, query_alt_id):
    qc=find_query(msa_can,query_can_id); qa=find_query(msa_alt,query_alt_id)
    if qc is None or qa is None: raise ValueError("query introuvable dans un MSA")
    lead1,units1=parse_units(str(qc.seq)); lead2,units2=parse_units(str(qa.seq))
    s1="".join(u['residue'] for u in units1); s2="".join(u['residue'] for u in units2)
    aln=global_align(s1,s2); ops=build_ops(aln,len(s1),len(s2))
    plan=merge_query(lead1,units1,lead2,units2,ops)
    return apply_plan(msa_can,plan,0), apply_plan(msa_alt,plan,1)
