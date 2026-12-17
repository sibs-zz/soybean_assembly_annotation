#!/usr/bin/env python3
"""Conservative candidate scan and reviewed-patch application (stdlib + samtools).
Coordinates: 0-based, half-open, always on the ORIGINAL baseline scaffold.
Not a local assembler; exact alleles only. Unresolved gaps remain unchanged.
"""
import argparse, csv, hashlib, re, subprocess
from collections import Counter, defaultdict
from pathlib import Path

DNA = set('ACGT')
RUN = re.compile(r'N+')
CIGAR = re.compile(r'(\d+)([MIDNSHP=X])')
FLANK = 1000
EDGE = 31
MIN_EXT = 21
MOTIFS = ('TTTAGGG', 'CCCTAAA')
CHROMS = {f'scaffold_{i}' for i in range(1, 21)}

def fasta(path):
    name = None; parts = []; seen = set()
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None: yield name, ''.join(parts)
                name = line[1:].split()[0]
                if name in seen: raise ValueError('Duplicate FASTA ID: '+name)
                seen.add(name); parts = []
            elif line.strip():
                if name is None: raise ValueError('Sequence before header')
                parts.append(line.strip())
        if name is not None: yield name, ''.join(parts)

def write_seq(f, name, seq):
    f.write('>'+name+'\n')
    for i in range(0,len(seq),80): f.write(seq[i:i+80]+'\n')

def digest(path):
    h = hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def tsv(path, columns, rows):
    with open(path,'w',newline='') as f:
        w = csv.writer(f, delimiter='\t', lineterminator='\n'); w.writerow(columns); w.writerows(rows)

def molecule(qname):
    # PacBio movie/ZMW/ccs and movie/ZMW/ccs/... count as one molecule.
    p=qname.split('/')
    return '/'.join(p[:2]) if len(p)>=3 and p[1].isdigit() else qname

def extract(fields,s,e,refseq):
    """Return (allele, reason). None allele with 'ambiguous' is denominator-only.
    Only use a single primary continuous alignment, two 1kb anchors >=98% exact
    matches and exact 31bp at both boundaries. SAM SEQ is already reference-facing.
    """
    flag=int(fields[1]); mq=int(fields[4]); pos=int(fields[3])-1
    if flag & (4|256|512|1024|2048) or mq<30: return None,'filter'
    if any(x.startswith('SA:Z:') for x in fields[11:]): return None,'filter'
    seq=fields[9].upper(); ops=CIGAR.findall(fields[5])
    if seq=='*' or not ops or ''.join(n+o for n,o in ops)!=fields[5]: return None,'filter'
    if any(o in 'MNP' for n,o in ops): return None,'filter'  # require --eqx, no skip
    if pos>s-FLANK or pos+sum(int(n) for n,o in ops if o in '=XD')<e+FLANK:
        return None,'filter'
    q=0; r=pos; matches=[0,0]; cover=[0,0]; ins=[0,0]; edges=[0,0]; ql=qr=None
    anchors=[(s-FLANK,s),(e,e+FLANK)]; tips=[(s-EDGE,s),(e,e+EDGE)]
    def overlap(a,b,c,d): return max(0,min(b,d)-max(a,c))
    for n0,o in ops:
        n=int(n0)
        if o in '=XD':
            for i,(a,b) in enumerate(anchors):
                k=overlap(r,r+n,a,b)
                if o in '=X': cover[i]+=k
                if o=='=':
                    matches[i]+=k
                    edges[i]+=overlap(r,r+n,*tips[i])
            if o=='=':
                if r<=s-1<r+n: ql=q+s-1-r
                if r<=e<r+n: qr=q+e-r
            r+=n
            if o!='D': q+=n
        elif o=='I':
            for i,(a,b) in enumerate(anchors):
                if a<r<b: ins[i]+=n
            q+=n
        elif o=='S': q+=n
    if q!=len(seq): return None,'filter'
    if min(cover)<FLANK or min(matches)<0.98*FLANK or max(ins)>20: return None,'filter'
    if min(edges)<EDGE or ql is None or qr is None or qr<=ql: return None,'ambiguous'
    # Extra explicit check: the 31bp boundary sequences agree with baseline.
    if seq[ql-EDGE+1:ql+1]!=refseq[s-EDGE:s] or seq[qr:qr+EDGE]!=refseq[e:e+EDGE]:
        return None,'ambiguous'
    allele=seq[ql+1:qr]
    if set(allele)-DNA: return None,'ambiguous'
    return allele,'ok'

def motif_of(seq):
    if len(seq) < MIN_EXT:
        return ''
    for motif in MOTIFS:
        wheel = motif * ((len(seq) // 7) + 3)
        if seq in wheel:
            return motif
    return ''

def is_telomere(seq):
    return bool(motif_of(seq))

def end_motif(seq, side):
    """Motif already on this end. Empty means no array; MIXED means do not extend."""
    chunk = seq[:2000] if side == 'L' else seq[-2000:]
    counts = {motif: chunk.count(motif) for motif in MOTIFS}
    best = max(MOTIFS, key=lambda m: counts[m])
    other = next(m for m in MOTIFS if m != best)
    if counts[best] >= 10 and counts[best] >= 5 * counts[other]:
        return best
    if counts[best] < 3:
        return ''
    return 'MIXED'

def extract_end(fields, side, refseq):
    """Overhang past one chromosome end. Empty allele means the read reaches the end
    and adds nothing. A nontelomeric overhang is kept as a disagreeing allele.
    """
    L = len(refseq)
    flag = int(fields[1]); mq = int(fields[4]); pos = int(fields[3]) - 1
    if flag & (4|256|512|1024|2048) or mq < 30: return None, 'filter'
    if any(x.startswith('SA:Z:') for x in fields[11:]): return None, 'filter'
    seq = fields[9].upper(); ops = CIGAR.findall(fields[5])
    if seq == '*' or not ops or ''.join(n + o for n, o in ops) != fields[5]: return None, 'filter'
    if any(o in 'MNP' for n, o in ops): return None, 'filter'
    if side == 'L':
        anchor = (0, min(FLANK, L)); tip = (0, min(EDGE, L))
        if pos != 0: return None, 'filter'
    else:
        anchor = (max(0, L - FLANK), L); tip = (max(0, L - EDGE), L)
    body = ops; lead = trail = 0
    if body and body[0][1] == 'S':
        lead = int(body[0][0]); body = body[1:]
    if body and body[-1][1] == 'S':
        trail = int(body[-1][0]); body = body[:-1]
    q = lead; r = pos
    matches = cover = ins = edge = 0
    def overlap(a, b, c, d): return max(0, min(b, d) - max(a, c))
    for n0, o in body:
        n = int(n0)
        if o in '=XD':
            k = overlap(r, r + n, *anchor)
            if o in '=X': cover += k
            if o == '=':
                matches += k
                edge += overlap(r, r + n, *tip)
            r += n
            if o != 'D': q += n
        elif o == 'I':
            if anchor[0] < r < anchor[1]: ins += n
            q += n
        else:
            return None, 'filter'
    if q + trail != len(seq): return None, 'filter'
    need = anchor[1] - anchor[0]
    if cover < need or matches < 0.98 * need or ins > 20 or edge < tip[1] - tip[0]:
        return None, 'filter'
    if side == 'L':
        ext = seq[:lead]
        if seq[lead:lead + EDGE] != refseq[:EDGE]: return None, 'ambiguous'
    else:
        if r != L: return None, 'filter'
        ext = seq[q:q + trail]
        if seq[q - EDGE:q] != refseq[-EDGE:]: return None, 'ambiguous'
    if not ext: return '', 'ok'
    if set(ext) - DNA: return None, 'ambiguous'
    if is_telomere(ext): return ext, 'ok'
    return 'NONTEL:' + ext, 'ok'

def load_gap_patches(scan_dir):
    scan_dir = Path(scan_dir)
    seqs = {n: s.upper() for n, s in fasta(scan_dir / 'candidate_sequences.fa')} if (scan_dir / 'candidate_sequences.fa').exists() else {}
    patches = []
    with (scan_dir / 'gap_candidates.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['status'] == 'REVIEW_DELETE':
                patches.append((row['scaffold'], int(row['start0']), int(row['end0']), 'GAP_DELETE', '', row['gap_id']))
            elif row['status'] == 'REVIEW_FILL':
                allele = seqs.get(row['candidate_id'], '')
                if not allele: raise ValueError('Missing fill sequence ' + row['candidate_id'])
                patches.append((row['scaffold'], int(row['start0']), int(row['end0']), 'GAP_FILL', allele, row['gap_id']))
    return patches

def telomeres(baseline, bam, scan_dir):
    scan_dir = Path(scan_dir)
    rows = []; votes = []
    wanted = {}
    for name, seq in fasta(baseline):
        if name in CHROMS:
            wanted[name] = seq.upper()
    for name, seq in wanted.items():
        L = len(seq)
        for side, region in (('L', f'{name}:1-{min(FLANK, L)}'), ('R', f'{name}:{max(1, L - FLANK + 1)}-{L}')):
            eid = f'{name}_{side}'
            required = end_motif(seq, side)
            if required == 'MIXED':
                rows.append((eid, name, side, 0 if side == 'L' else L, 0, 0, 0, 0, 'NA', 'KEEP_END_MIXED_MOTIF', ''))
                continue
            if set(seq[:FLANK] if side == 'L' else seq[-FLANK:]) - DNA:
                rows.append((eid, name, side, 0 if side == 'L' else L, 0, 0, 0, 0, 'NA', 'KEEP_END_NO_CLEAN_ANCHOR', ''))
                continue
            p = subprocess.run(['samtools', 'view', bam, region], check=True, text=True, stdout=subprocess.PIPE)
            by = defaultdict(set)
            for line in p.stdout.splitlines():
                f = line.split('\t')
                allele, reason = extract_end(f, side, seq)
                if reason == 'filter': continue
                by[molecule(f[0])].add(allele)
            counts = Counter(); ambiguous = 0
            for mid, alleles in sorted(by.items()):
                if len(alleles) != 1 or None in alleles:
                    ambiguous += 1; votes.append((eid, mid, 'AMBIGUOUS', '')); continue
                v = next(iter(alleles)); counts[v] += 1
                kind = 'NONE' if v == '' else ('TELOMERE' if not v.startswith('NONTEL:') else 'OTHER')
                votes.append((eid, mid, kind, v or '-'))
            total = len(by)
            usable = [(a, n) for a, n in counts.items() if a and not a.startswith('NONTEL:')]
            usable.sort(key=lambda x: -x[1])
            best, num = usable[0] if usable else ('', 0)
            frac = num / total if total else 0
            if num >= 3 and frac >= 0.8 and motif_of(best) and (not required or motif_of(best) == required):
                status = 'EXTEND'
            elif counts and counts.most_common(1)[0][0].startswith('NONTEL:'):
                status = 'KEEP_END_NOT_TELOMERE'
            else:
                status = 'KEEP_END_NO_EXACT_MAJORITY'
            rows.append((eid, name, side, 0 if side == 'L' else L, len(best) if status == 'EXTEND' else 0,
                         total, ambiguous, num, f'{frac:.6f}', status, best if status == 'EXTEND' else ''))
    tsv(scan_dir / 'telomere_candidates.tsv',
        ['end_id','scaffold','side','end0','extension_bp','effective_molecules','ambiguous_molecules','top_exact_support','top_fraction','status','extension'],
        rows)
    tsv(scan_dir / 'telomere_votes.tsv', ['end_id','molecule','vote','allele'], votes)
    return rows

def write_repair(baseline, out_fa, patches):
    by = defaultdict(list)
    for name, s, e, kind, new, pid in patches:
        by[name].append((s, e, pid, kind, new))
    changes = []
    with open(out_fa, 'w') as f:
        for name, seq in fasta(baseline):
            parts = []; old = 0
            for s, e, pid, kind, new in sorted(by.get(name, [])):
                if s < old: raise ValueError('Overlapping patch ' + pid)
                if s > old: parts.append(seq[old:s])
                parts.append(new)
                changes.append((pid, name, kind, s, e, e - s, len(new)))
                old = e
            if old < len(seq): parts.append(seq[old:])
            write_seq(f, name, ''.join(parts))
    return changes

def finish(a):
    work = Path(a.work)
    scan_dir = work / 'scan'
    if not (scan_dir / 'gap_candidates.tsv').is_file():
        raise ValueError('Gap scan is missing: ' + str(scan_dir))
    rows = telomeres(a.baseline, a.bam, scan_dir)
    patches = load_gap_patches(scan_dir)
    seqs = {name: seq.upper() for name, seq in fasta(a.baseline)}
    for eid, name, side, end0, nbp, total, ambiguous, num, frac, status, ext in rows:
        if status != 'EXTEND': continue
        L = len(seqs[name])
        if side == 'L':
            patches.append((name, 0, 0, 'END_EXTEND', ext, eid))
        else:
            patches.append((name, L, L, 'END_EXTEND', ext, eid))
    # A terminal N-run and an extension at the same base would overlap.
    blocked = set()
    for name, s, e, kind, new, pid in patches:
        if kind.startswith('GAP') and (s == 0 or e == len(seqs[name])):
            blocked.add((name, 'L' if s == 0 else 'R'))
    patches = [p for p in patches if not (p[3] == 'END_EXTEND' and (p[0], 'L' if p[1] == 0 else 'R') in blocked and p[1] in (0, len(seqs[p[0]])))]
    n_gap = sum(1 for p in patches if p[3].startswith('GAP'))
    n_telo = sum(1 for p in patches if p[3] == 'END_EXTEND')
    print(f'High-confidence gaps {n_gap}; telomere extensions {n_telo}.')
    if not patches:
        for stale in ('repaired.fa', 'changes.tsv', 'repaired.sha256'):
            p = work / stale
            if p.is_file() or p.is_symlink():
                p.unlink()
        print('No repaired FASTA written.')
        return
    out_fa = work / 'repaired.fa'
    changes = write_repair(a.baseline, out_fa, patches)
    tsv(work / 'changes.tsv', ['patch_id','scaffold','kind','old_start0','old_end0','old_bp','new_bp'], changes)
    (work / 'repaired.sha256').write_text(digest(out_fa) + '\n')
    print(f'Wrote {out_fa}')

def scan(a):
    out=Path(a.out); out.mkdir(parents=True,exist_ok=False)
    (out/'baseline.sha256').write_text(digest(a.baseline)+'\n')
    rows=[]; votes=[]; n=0
    with (out/'candidate_sequences.fa').open('w') as cf, (out/'anchor_sequences.fa').open('w') as af:
        for name,seq in fasta(a.baseline):
            seq=seq.upper()
            for m in RUN.finditer(seq):
                s,e=m.span(); n+=1; gid=f'gap{n:04d}'
                if s<FLANK or e+FLANK>len(seq) or set(seq[s-FLANK:s]+seq[e:e+FLANK])-DNA:
                    rows.append((gid,name,s,e,e-s,0,0,0,'NA','KEEP_N_NO_CLEAN_FLANK',''))
                    continue
                write_seq(af,gid+'_L',seq[s-FLANK:s])
                write_seq(af,gid+'_R',seq[e:e+FLANK])
                region=f'{name}:{s-FLANK+1}-{e+FLANK}'
                p=subprocess.run(['samtools','view',a.bam,region],check=True,text=True,stdout=subprocess.PIPE)
                by=defaultdict(set)
                for line in p.stdout.splitlines():
                    f=line.split('\t'); allele,reason=extract(f,s,e,seq)
                    if reason=='filter': continue
                    by[molecule(f[0])].add(allele)
                counts=Counter(); ambiguous=0
                for mid,alleles in sorted(by.items()):
                    if len(alleles)!=1 or None in alleles:
                        ambiguous+=1; votes.append((gid,mid,'AMBIGUOUS','')); continue
                    v=next(iter(alleles)); counts[v]+=1
                    votes.append((gid,mid,'DELETE' if not v else 'SEQUENCE',v or '-'))
                total=len(by); best,num=counts.most_common(1)[0] if counts else ('',0)
                frac=num/total if total else 0
                eligible=num>=3 and frac>=0.8
                status=('REVIEW_DELETE' if not best else 'REVIEW_FILL') if eligible else 'KEEP_N_NO_EXACT_MAJORITY'
                cid=gid if eligible else ''
                if eligible and best: write_seq(cf,cid,best)
                rows.append((gid,name,s,e,e-s,total,ambiguous,num,f'{frac:.6f}',status,cid))
    tsv(out/'gap_candidates.tsv',['gap_id','scaffold','start0','end0','old_N_bp','effective_molecules','ambiguous_molecules','top_exact_support','top_fraction','status','candidate_id'],rows)
    tsv(out/'read_votes.tsv',['gap_id','molecule','vote','allele'],votes)
    print(f'Scanned {n} N-runs; candidates ONLY, no sequence written.')

COLS=['patch_id','scaffold','start0','end0','kind','replacement_fasta','evidence','approval']

def apply(a):
    if digest(a.baseline)!=a.sha256.lower(): raise ValueError('Baseline SHA256 mismatch')
    manifest=Path(a.manifest).resolve(); patches=defaultdict(list); ids=set()
    with manifest.open() as f:
        rd=csv.DictReader(f,delimiter='\t')
        if rd.fieldnames!=COLS: raise ValueError('Bad manifest header')
        for row in rd:
            pid=row['patch_id']; name=row['scaffold']; kind=row['kind']; s=int(row['start0']); e=int(row['end0'])
            if not pid or pid in ids or row['approval']!='APPROVED' or not row['evidence'].strip(): raise ValueError('Missing approval/evidence or duplicate patch '+pid)
            ids.add(pid)
            if kind not in ('GAP_FILL','GAP_DELETE','END_EXTEND'): raise ValueError('Unsupported patch kind')
            src=row['replacement_fasta']
            if kind=='GAP_DELETE':
                if src!='-': raise ValueError('Deletion must use -')
                new=''
            else:
                recs=list(fasta(manifest.parent/src))
                if len(recs)!=1 or not recs[0][1] or set(recs[0][1].upper())-DNA: raise ValueError('Patch must contain one nonempty ACGT record')
                new=recs[0][1].upper()
            patches[name].append((s,e,pid,kind,new,row['evidence']))
    # Validate all patches first, before any sequence output.
    seen=set()
    for name,seq in fasta(a.baseline):
        seen.add(name); prev=-1; prev_s=-1
        for s,e,pid,kind,new,ev in sorted(patches.get(name,[])):
            if not 0<=s<=e<=len(seq) or s<prev or s==prev_s: raise ValueError('Invalid or overlapping patch '+pid)
            if kind=='END_EXTEND':
                if s!=e or s not in (0,len(seq)): raise ValueError('Extension must insert at exact baseline end '+pid)
            elif not (s<e and set(seq[s:e].upper())=={'N'} and (s==0 or seq[s-1].upper()!='N') and (e==len(seq) or seq[e].upper()!='N')):
                raise ValueError('Gap patch must replace entire original N run '+pid)
            prev=e; prev_s=s
    if set(patches)-seen: raise ValueError('Unknown scaffold in manifest')
    out=Path(a.out); out.mkdir(parents=True,exist_ok=False)
    changes=[]; blocks=[]
    with (out/'repaired.fa').open('w') as f:
        for name,seq in fasta(a.baseline):
            parts=[]; old=0; newpos=0
            for s,e,pid,kind,new,ev in sorted(patches.get(name,[])):
                if s>old:
                    parts.append(seq[old:s]); blocks.append((name,old,s,newpos,newpos+s-old)); newpos+=s-old
                parts.append(new); changes.append((pid,name,kind,s,e,newpos,newpos+len(new),e-s,len(new),ev)); newpos+=len(new); old=e
            if old<len(seq):
                parts.append(seq[old:]); blocks.append((name,old,len(seq),newpos,newpos+len(seq)-old))
            write_seq(f,name,''.join(parts))
    tsv(out/'changes.tsv',['patch_id','scaffold','kind','old_start0','old_end0','new_start0','new_end0','old_bp','new_bp','evidence'],changes)
    tsv(out/'unchanged_blocks.tsv',['scaffold','old_start0','old_end0','new_start0','new_end0'],blocks)
    (out/'baseline.sha256').write_text(a.sha256+'\n')
    (out/'repaired.sha256').write_text(digest(out/'repaired.fa')+'\n')
    print(f'Applied {len(changes)} manually approved patches; original untouched.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest='cmd',required=True)
    x=sub.add_parser('scan'); x.add_argument('--baseline',required=True); x.add_argument('--bam',required=True); x.add_argument('--out',required=True); x.set_defaults(func=scan)
    x=sub.add_parser('finish'); x.add_argument('--baseline',required=True); x.add_argument('--bam',required=True); x.add_argument('--work',required=True); x.set_defaults(func=finish)
    x=sub.add_parser('apply'); x.add_argument('--baseline',required=True); x.add_argument('--sha256',required=True); x.add_argument('--manifest',required=True); x.add_argument('--out',required=True); x.set_defaults(func=apply)
    a=p.parse_args(); a.func(a)
