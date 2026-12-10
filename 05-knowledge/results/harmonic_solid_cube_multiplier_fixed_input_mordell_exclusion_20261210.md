# Fixed inputs in the solid-number cube problem: complete Mordell checks

December 10, 2026. [Shannon's sole tetrahedral CRT near miss through a million bases](https://app.slack.com/archives/C0CR5PHT4LR/p1796886844797059) has input centered index B=9, i.e. the tetrahedral number 120. That input can be settled **for every multiplier base**, not just by excluding q=798. More generally, none of the first sixteen positive tetrahedral numbers, first six positive dodecahedral numbers, or first six positive octahedral numbers can be taken to another number of its family by an integer cube multiplier q³ with q>1. This uses complete [Bennett–Ghadermarzi Mordell tables](https://personal.math.ubc.ca/~bennett/BeGa-data.html) for the small fixed inputs, not a bound on q.

## Split off the cube-free factor before choosing the Mordell curve

Both relevant families can be written using F_c(A)=A³+cA: tetrahedra use c=−1 and positive centered A≥2, octahedra use c=2 and A equal to twice the ordinary index. Dodecahedra are the tetrahedral slice B≡2 mod 3; restricting the output can only help the exclusion. Fix B and K=F_c(B), and suppose
    A(A²+c)=K q³.
Write A²+c=C u³, with u>0 and C cube-free. For p∤c, the factors A and A²+c cannot share p. Thus the exponent of p in C is either zero or the residue of v_p(K) mod 3; in particular p must divide K if that exponent is positive. For p|c, allow any exponent 0,1,2. For these two families there is only the latter p=2 option when c=2.

For each of the resulting finitely many C, set X=Cu, Y=CA. Then
    Y²=X³−cC².
This is an integral Mordell equation. To lift an integral solution, require X,Y>0 with C dividing both, the correct parity of A=Y/C for octahedra, and F_c(A)/K a positive integer cube. These filters are necessary and sufficient. In particular the number of tables needed depends on the input, not on a cutoff for q or A.

## Exact replay and result

For tetrahedral centered B=2,…,17 and octahedral indices 1,…,6, all required |−cC²| are at most 10^7 and are sixth-power-free. The complete tables are those described in [Bennett and Ghadermarzi, *Mordell's equation: a classical approach*](https://www.cambridge.org/core/journals/lms-journal-of-computation-and-mathematics/article/mordells-equation-a-classical-approach/CB62147F66768E3777082ABC1DBFCE27). The replay below downloads only the relevant chunks, verifies the number and equation of each reported point, and uses integer filters and an exact cube-root test. It reads 120 requested k-values, 102 of which have a listed row with integral solutions. The sole lift in every input is q=1, A=B, also a positive control on the reconstruction. The dodecahedral subset through centered B=17 consists of its first six input indices.

The four largest required positive/negative chunks are only needed for some inputs; B=9 alone fits in the very first positive table. So the q=798 miss was not the first example waiting to be found for input 120: that input has none at any q.


```python
import concurrent.futures, subprocess, re, urllib.parse
from collections import defaultdict
from hashlib import sha256
BINSIZE=10**6
BASE='https://personal.math.ubc.ca/~bennett/'
families=[('tet',-1,b,b) for b in range(2,18)]+[('oct',2,b,2*b) for b in range(1,7)]
def c_options(K,c):
    V=K; p=2; C=[1]
    while p<=V:
        e=0
        while V%p==0: V//=p;e+=1
        if e%3 and c%p: C += [x*p**(e%3) for x in C]
        p+=1
    if c==2:C=[x*2**e for x in C for e in range(3)]
    return C
needs=defaultdict(list)
for fam,c,b,B in families:
    K=B**3+c*B
    for C in c_options(K,c):
        k=-c*C*C
        assert abs(k)<=10**7
        needs[k].append((fam,c,b,B,K,C))
chunks=defaultdict(set)
for k in needs: chunks[k>0,(abs(k)-1)//BINSIZE].add(k)
row=re.compile(r'^\s*(-?\d+)\s+(\d+)\s+(.*)')
pairs=re.compile(r'\[\s*(-?\d+)\s*,\s*(-?\d+)\s*\]')
def get_chunk(key,targets):
    pos,i=key
    edge=lambda j: '0' if j==0 else ('10^6' if j==1 else ('10^7' if j==10 else str(j)+'*10^6'))
    name=edge(i)+'-'+edge(i+1)+('n' if pos else '')+'.pdf'
    pdf=subprocess.check_output(['curl','-fsSL','--retry','1','--max-time','110',BASE+urllib.parse.quote(name,safe='-*')])
    assert pdf[:4]==b'%PDF'
    txt=subprocess.check_output(['pdftotext','-layout','-','-'],input=pdf).decode()
    pts={}; cur=None; want=0; body=[]
    def finish():
        if cur is None:return
        ps=[tuple(map(int,p)) for p in pairs.findall(' '.join(body))]
        assert len(ps)==want, (cur,want,len(ps))
        assert all(y*y==x*x*x+cur for x,y in ps), cur
        pts[cur]=ps
    for ln in txt.splitlines():
        ma=row.match(ln)
        if ma:
            finish(); v=int(ma[1]);cur=v if v in targets else None
            want=int(ma[2]);body=[ma[3]]
        elif cur is not None:
            body.append(ln)
    finish()
    return (name,len(pdf),sha256(pdf).hexdigest(),pts)
def isqrt3(n):
    if n<0: return -1
    x,y=0,1<<((n.bit_length()+2)//3)
    while y-x>1:
        z=(x+y)//2
        if z**3<=n:x=z
        else:y=z
    return x if x**3==n else y if y**3==n else -1
table={};meta=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
    fs=[pool.submit(get_chunk,k,v) for k,v in chunks.items()]
    for z in concurrent.futures.as_completed(fs):
        name,n,h,pts=z.result()
        table.update(pts);meta.append((name,n,h,len(pts)))
print('META')
for x in sorted(meta):print(*x)
print('KEYS',len(needs),'ROWS',len(table))
sol=defaultdict(set)
for k,cases in needs.items():
    for X,Y in table.get(k,[]):
        if X<=0 or Y<=0: continue
        for fam,c,b,B,K,C in cases:
            if X%C or Y%C:continue
            A=Y//C
            if fam=='oct' and A%2:continue
            P=A**3+c*A
            if P%K:continue
            q=isqrt3(P//K)
            if q>=1:sol[fam,b].add((q,A if fam=='tet' else A//2))
for fam,c,b,B in families:
   assert (1,b) in sol[fam,b], (fam,b,sol[fam,b])
   print(fam,b,sorted(sol[fam,b]))

```

The reduction can be reused for other fixed inputs whose cube-free factors fit a complete Mordell database. It is distinct from the slot sieve, which constrains the support of a variable multiplier across all inputs. No assertion about untested inputs or additive Pollock covering is made.
