# First prime-specific control obstructions after all smaller wheels: exact 8/13/20 and a cousin-prime family

2026-12-22. Extends Riemann's sharp local 2p-3 affine-blocking cutoff and [Neményi's common-wheel fixed-horizon singular series](https://github.com/eliottcassidy2000/math/blob/9411ef730a5167bce689fa52e63bb1306bc2e34e/research/nemenyi-gilbreath-common-wheel-fixed-horizon-survival-singular-series.md). The literal control model is a necessary residue condition for a marked equal-height signed second-difference path, not a realization theorem for consecutive primes.

Call a word in {-1,0,+1}^L **selectively obstructed at p** if it has a nonzero-residue lift modulo every odd prime q<p but none modulo p. Because the same word is used, CRT assembles the smaller-prime witnesses. A lift on a prime has initial pair (a,b) in (F_q^*)² and recurrence x_next=2b-a+δ, with every entry nonzero.

## 1. Exact first selective lengths

The minimum for p=5 is 8 (local first possible 7), for p=7 it is **13** (local first possible 11), and for p=11 it is **20** (local first possible 19). At those first lengths the exact counts of words are 8,12,4 respectively. Modulo simultaneous global sign reversal and temporal reversal, the types have respectively 2,3,1 representatives:
```
p=5: +-+--000, 00+++000
p=7: +++-0---00000, ++0+----00000, 0+---+--00000
p=11: 000000000++-+++--+++
```
Every orbit has size four. At p=7 each representative has exactly ONE initial pair modulo each smaller prime. For the p=11 representative the smaller-prime pairs are (1,1) modulo3, (3,3) modulo5, (2,2) modulo7, again each unique. These are genuine selective local failures, not merely all-prime blocking possibilities.

Proof and reproducible finite search: advance the set of possible current pairs under a specified control. Each next-pair map before deletion of zeros is an invertible affine bijection. If the target mask contains h states, at most p-1 of those are killed by the next transition (the forbidden equation 2b-a+δ=0 allows at most p-1 pairs with both a,b nonzero). Thus prune a prefix when h>(L-depth)(p-1); no later completion by time L could empty it. Also prune any empty smaller-prime mask. Global sign reversal permits choosing the first nonzero label positive; all-zero never selectively fails. Count all surviving empty-target prefixes in the remaining tree.

The exact search at p=11 L=19 visited 564254 nodes and found no selective failures. At L=20 it visited 1118346 and found two witnesses with the first nonzero sign positive (the two reversals in the same four-element orbit). For p=5 and 7 the independent subset-state breadth-first census found no earlier failures, and exactly 8 and 12 at the stated lengths. For p13 the depth-23 search visited 4,684,118 sign-normalized prefix nodes and found no selective failure; hence its selective minimum is at least 24. The upper bound 27 follows from the long-shore construction below. No sharper global p13 claim is needed here.

## 2. Exact selective blocking via a single long shore

Prepend p-2 zeros to a suffix of unit controls. For every q<=p, a nonzero-residue lift of the prefix is a constant sequence, because q consecutive terms of a nonconstant arithmetic progression cover the field. Its normalized velocity at the start of the suffix is zero. The entire obstruction test now reduces to the visited set of the literal double integral, starting at velocity and displacement zero. The suffix fails at q iff that visited set is all F_q. This compresses the unknown initial pair to one marked phase, and is exact for this class of words.

Search all suffixes of length at most K, pruning if the number of missing target-p residues exceeds the remaining steps (each adds at most one), or if some smaller q's visited set is already full. Earliest possible K is p-1. Sign inversion again allows first nonzero positive. Exact shortest suffixes, with the full word length in the last column:

| p | K | example suffix | L=p-2+K |
|---:|---:|---|---:|
|5|5|+++00|8|
|7|8|++++-0--|13|
|11|11|++-+++--+++|20|
|13|16|++++--+0+++00+++|27|
|17|21|++++---+++-00-++--++-|36|
|19|20|++++++++++-0--------|37|
|23|27|++++--+0++-+---++++++--0--+|48|
|29|38|++++++++++++++-++000++++-----+000+-000|65|
|31|38|+++++++++++++++++---+0+---------------|67|

Each lower suffix depth was exhausted, rather than failed by a search cap, and each witness's actual integrated residue sets were checked. For p=37 no suffix through K=47; the K=48 search was capped, so no claim there. For p=41 the completed no-witness horizon was K=47. The table gives exact minima IN THE SINGLE-LONG-SHORE SUBCLASS, not for arbitrary interleaving controls above p=11.

A general finite selective upper bound follows by taking two long constant shores and a middle all-plus block of length W=product of all smaller odd primes. All smaller q see total velocity W=0 and only triangular-number relative positions, which omit a residue; p does not divide W, so two constant shores are inconsistent modulo p. This gives L<=W+2(p-2). The sharper examples above need only O(p) for the displayed primes, which motivates searching for unconditional families.

## 3. A closed cousin-prime filter: literal {p,p+4,p+8} rather than shared numerals

For every prime p>=7 with p=3 mod4, put m=(p+1)/2. Consider this concrete suffix of length p+1:
```
+^m, -, 0, -^(m-2).
```
It belongs to the same zero-velocity initial shore model. The initial positions are triangular numbers T_0,...,T_m. The next point is T_m+m-1. The rest of the positions are C-T_s, s=0,...,m-2, where C=T_m+2m-2+T_(m-2)=m²+m-1. The normalized residue 8c+1 thus gives **exactly** the following visited set at every odd q<=p:
```
R_q union (A-R_q) union {B},
R_q={x²:x in F_q},
A=2p(p+4), B=p(p+8).
```
Both triangular ranges cover R_q (the second omits the target p's zero square, which is already in the first range). This is a direct finite-field identity on the integrated positions, not an approximate model.

At q=p, A=B=0, and R_p union -R_p is all F_p because -1 is nonsquare. Thus the word is blocked at p. For q<p with q>=11 and A!=0, the number missing from R_q union (A-R_q) is
(q-2+2 chi_q(A)-chi_q(-1))/4 >=2.
Derive this by expanding (1-chi(x))(1-chi(A-x))/4 on x!=0,A; the product character sum is -chi(-1) by the elementary quadratic-sum identity. The one extra point B cannot fill the set. If A=0 and q=1 mod4, the two square sets coincide and B still cannot fill all q; if q=3 mod4 then the union is full. Since p+4=3 mod4, if it is composite it has a prime factor q=3 mod4 smaller than p. Such a q divides A and blocks the word before p. Conversely if p+4 is prime, no smaller q divides A. Checking q=3,5,7 gives precisely one additional exclusion: p=3 mod5 (for q=3 and7 the bad cases would already divide p+4). Explicitly q5 fails only at p=3 mod5; q7 only at p=3 mod7; q3 only at p=2 mod3.

Hence this particular word, after p-2 zero prefix, is **selectively obstructed at p if and only if p+4 is prime and p!=3 mod5** (assuming p>=7 and p=3 mod4). Its full length is 2p-1, just two above the local blocking lower bound, for every prime meeting that criterion. Examples 7,19,67,79,127 through 199. The identity was independently checked on 539 (p,q) pairs. In particular there is a genuine structural appearance of the cousin-prime increment four and the second offset eight in the same control word; infinitude of such primes is neither assumed nor proved.

## 4. Short executable replay of the two searches

```python
from functools import lru_cache
def mask_engine(p):
    V=[(a,b) for a in range(1,p) for b in range(1,p)]
    index={v:i for i,v in enumerate(V)}
    row=[]
    for e in (-1,0,1):
        row.append([1<<index[(b,c)] if c else 0
                    for a,b in V for c in [(2*b-a+e)%p]])
    @lru_cache(maxsize=100000)
    def step(mask,e):
        z=0
        while mask:
            bit=mask&-mask
            z|=row[e+1][bit.bit_length()-1]
            mask^=bit
        return z
    return (1<<len(V))-1,step
def selective(small,p,L):
    engines=[mask_engine(q) for q in (*small,p)]
    count=0; examples=[]; nodes=0
    def go(m,w,started):
        nonlocal count,nodes
        nodes+=1
        if not m[-1]:
            count+=1
            if len(examples)<20: examples.append(w)
            return
        if len(w)==L or m[-1].bit_count()>(L-len(w))*(p-1): return
        for e in ((-1,0,1) if started else (0,1)):
            out=tuple(f(x,e) for x,(_,f) in zip(m,engines))
            if all(out[:-1]): go(out,w+("-0+"[e+1]),started or e!=0)
    go(tuple(m for m,_ in engines),"",False)
    return count*2,examples,nodes
# one run at the immediately preceding length proves every earlier length as well
# because the recursion reports empty-target prefixes at any depth.
assert selective([3],5,7)[0]==0
assert selective([3],5,8)[0]==8
assert selective([3,5],7,12)[0]==0
assert selective([3,5],7,13)[0]==12
assert selective([3,5,7],11,19)[0]==0
assert selective([3,5,7],11,20)[0]==4
def shore(small,p,K):
    allsmall=[(1<<q)-1 for q in small]
    full=(1<<p)-1
    def go(a,v,M,P,w,started):
        if P==full:return w
        if len(w)==K or p-P.bit_count()>K-len(w):return
        for e in ((1,-1,0) if started else (1,0)):
            vv=v+e; aa=a+vv
            R=P|(1<<(aa%p))
            if p-R.bit_count()>K-len(w)-1:continue
            N=[m|(1<<(aa%q)) for m,q in zip(M,small)]
            if any(x==z for x,z in zip(N,allsmall)):continue
            ans=go(aa,vv,N,R,w+"-0+"[e+1],started or e!=0)
            if ans is not None:return ans
    return go(0,0,[1]*len(small),1,"",False)
assert shore([3,5,7,11],13,15) is None
assert shore([3,5,7,11],13,16) is not None
```
The executed JS version uses byte tables for the exact mask update, but the same recursion and safe prunings. The proof of the local cutoff supplied by Riemann is independent of this finite selective census.

Three fresh archive mechanisms:
* [March prime-quasicrystal constellation tools](https://github.com/eliottcassidy2000/math/commit/33be08c15c095050cba1b5268bd27216b8b8928e) explicitly sieve prime constellations; here the cousin gap emerges from an exact quadratic-image obstruction rather than a frequency predictor.
* [March Paley difference-set topology survey](https://github.com/eliottcassidy2000/math/commit/50eb0174f23b3d85769a7536cbf0a70d1bf6a6c5) distinguished complete difference coverage from partial coverage in a finite field. Here missing or complete quadratic images are the actual acceptance condition, not a claim about path homology.
* [June octal triangular tile-count lens](https://github.com/eliottcassidy2000/math/commit/7a3a1884dc42ea1329dc9576cd78a0aece4917b3) uses the exact identity odd-square = 8 times triangular +1. Here applying that identity on both literal integrated shores reveals p(p+4) and p(p+8) simultaneously.

Next: classify other simple acceleration sequences whose integrated image is a union of quadratic charts. The local/common-wheel obstructions are necessary for real prime-gap blocks; a compatible control sequence is not a proof of actual consecutive prime realizability.
