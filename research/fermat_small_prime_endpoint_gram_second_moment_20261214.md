# A second-moment lower bound for the small prime at the Fermat quotient ceiling

At **68,400 wrong replies**, any distinct-slot quotient bank retaining the original 21 small slots requires at least **159 total small-prime slots**, even with every large slot available. With the three large omissions `0,257,95373` fixed, it requires at least **163**. This improves the preceding [158 and 162 cut-count bounds](https://github.com/eliottcassidy2000/math/blob/40612e3fb7461e18737447a2c1740c432e003cee/research/fermat_mixed_ceiling_small_rail_158_213_20261214.md) by one each. This is about full recovery of the quotient, not ordinary Fermat primality or full-phase decoding.

## Those many near-ties cannot occur

There are 198,450 small-prime phase pairs across opposite CRT residues, 315² at each of (0,2) and (1,3). The required minimum distance on those pairs is 79 if the large bank is complete, or 81 with the three omissions. This is the [exact CRT rectangular handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md), not an average over large labels. At candidate lengths m=158 and m=162 respectively, that distance is exactly m/2. Let d_e be the distance on an opposite pair e and h_e=m−2d_e its signed correlation. Thus every h_e lies in [−m,0].

The exact distinct-column cut total supplies a sharp bound on the *surplus* `sum_e(d_e−m/2)`: at most 43,356 for m=158, and 44,460 for m=162. These are computed by keeping the mandatory slot costs and taking the highest remaining individual cuts. For nonpositive h_e, pointwise h_e²≤−m h_e. Hence the square sum of correlations satisfies
```
sum_e h_e² <= 2*m*surplus <= 88920*m
```
in both cases. The sign restriction is crucial; a first-moment cut bound by itself does not rule out these budgets.

## A certified Gram floor for the physical columns

For site i and slot k let σ_i(k) be its ±1 answer. Regard slot k as a column on the opposite-pair set, with entry σ_i(k)σ_j(k). Let G be the 2521-by-2521 Gram matrix of these columns. It is efficient to produce G without storing 198,450 rows: let C_r be the 315-by-2521 signed answer matrix at residue r, and K_r=C_r^T C_r. Then
```
G = K_0 ⊙ K_2 + K_1 ⊙ K_3
```
where ⊙ multiplies entries separately. For the indicator x of a retained bank, the squared correlation total is precisely x^T G x.

The replay certifies `G >= 89996 I`. Cholesky only **proposes** a factor for `G−90000I`. The factor is rounded to an integer matrix R with scale 65536, and we directly check the scaled residual `(G−90000I)*65536²−RR^T`. Its maximum absolute row sum is 14,137,018,151, less than 4·65536². Therefore its symmetric operator norm is below 4·65536², and the resulting Gram floor follows. The rounded matrix products and residual sums stay within the exact integer range of binary64, as checked below; none of the proof relies on accepting a floating-point eigenvalue estimate.

It follows that `sum h_e² >= 89996*||x||²=89996*m`, contradicting the stated first-moment implication at both lengths. A smaller feasible bank could be padded to the excluded length with distinct physical slots; hence all smaller banks fail as well. The existing 213-slot witness yields 163–213 for the specified large-bank puncture.

The archive's [pair-shell two-trace certificate](https://github.com/eliottcassidy2000/math/blob/db82330d6a6f150f11d8dd1ce37e24024e6eabd0/research/fermat_clebsch_gewirtz_pair_shell_trace_gap_20261214.md) suggests the useful transfer: a marginal count can allow a near-saturated board, while a named second moment makes its attempted near-ties impossible.

## Replay (Python 3 and NumPy)

```python
import numpy as np
P=2521
square=np.zeros(P,dtype=np.int8)
square[(np.arange(P,dtype=np.int64)**2)%P]=1
Z=np.zeros((1260,P),dtype=np.float64)
K=np.arange(P,dtype=np.int64)
for t in range(1260):
 n=t+8
 a=pow(2,pow(2,n-1,1260),P)
 C=pow(2,2*n+3,P)
 x=(a+1+C*K)%P
 Z[t]=1-2*square[(x*x-a*a-1)%P]
Gs=[Z[i::4].T@Z[i::4] for i in range(4)]
B=Gs[0]*Gs[2]+Gs[1]*Gs[3]
del Gs
print("diagonal",B.diagonal().min(),B.diagonal().max(),flush=True)
cut=90000
B.flat[::P+1]-=cut
L=np.linalg.cholesky(B)
M=np.rint(L*65536)
del L
S=65536**2
maxnorm=0.0
maxabs=0.0
for a in range(0,P,128):
 R=B[a:a+128]*S-M[a:a+128]@M.T
 maxabs=max(maxabs,float(np.max(np.abs(R))))
 maxnorm=max(maxnorm,float(np.max(np.sum(np.abs(R),axis=1))))
print("minimum factor diagonal",M.diagonal().min(),"residual max",maxabs,"scaled row sum",maxnorm,"denominator",S,flush=True)
assert np.max(np.sum(M*M,axis=1))<2**52
assert maxnorm<2**53
assert maxnorm<4*S
assert np.max(np.abs(B))*S+np.max(np.sum(M*M,axis=1))<2**53

old=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961]
ones=[np.sum((1-Z[i::4])/2,axis=0).astype(np.int64) for i in range(4)]
a,b,c,d=ones
w=315*(a+b+c+d)-2*(a*c+b*d)
reserve=int(np.sum(w[old]))
available=sorted((int(x) for j,x in enumerate(w) if j not in old),reverse=True)
excess=[reserve+sum(available[:m-len(old)])-198450*t for m,t in [(158,79),(162,81)]]
assert reserve==2084381 and excess==[43356,44460]
assert cut-4>2*max(excess)
print("cut surpluses",excess,"certified Gram floor",cut-4)

```


## Update: 204 slots and an unmarked Gram check

Keeping every nonconstant large slot, take [the 205-slot bank](https://github.com/eliottcassidy2000/math/blob/5f0dafc3bb8bb91a20646cad6fc78df8172dd25e/research/fermat_mixed_endpoint_global_274340_to_274381_20261214.md), remove **3, 90, 182**, and insert **1944 and 2177**. This retains all 21 mandatory slots and gives **204 small slots**, or **274,380 total**. The [mixed large-slot branch lower bound](https://github.com/eliottcassidy2000/math/blob/3a4b15dba6d861126293dfbbb02e7ca89930532c/research/fermat_mixed_quotient_endpoint_all_768_maximum_punctures_erdos_20261214.md) gives 274,340. The three-for-two search retains named pair constraints: a pair at distance 79 cannot lose all three slots, and any pair left at 77 must be cut by both replacements. This is a finite bank certificate, not optimality at 204.

In the Gram proof, using `cut=150000` and asserting `maxnorm<3*S` gives **G ≥ 149997 I on all 2,521 raw columns**, including the constant slot. The scaled residual row-sum maximum is 9,728,400,935. Without mandatory slots, the maximum cut surpluses at m=158,160,162 for respective demands 79,80,81 are at most 48,543,49,095,49,647. Twice each is below the Gram floor, so those three budgets are impossible without marking. This independently complements [the Fourier-block certificate](https://github.com/eliottcassidy2000/math/blob/8c94ff931492be2060620c32ca98abcd4c2b179a/research/hadamard_fermat_mixed_ceiling_small_bank_205_fourier_gram_20261214.md), whose smaller blocks give a 140,000 floor on nonconstant columns. The marked orbit bounds are stronger but require the retained inventory.

```js

function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

const K=[7,24,26,31,35,41,42,63,74,75,79,98,99,112,113,116,119,143,145,149,151,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1944,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2177,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}
const U=rows(p,1260,1260),V=rows(q,128,64),get=(a,k)=>(a[k>>5]>>>(k&31))&1;
const target=136801, F=Array.from({length:4},()=>Array(4).fill(999999));
for(let a=0;a<64;a++)for(let b=a+1;b<64;b++)if(a>>2!==b>>2){
 let d=0;for(let i=0;i<V[a].length;i++)d+=pop(V[a][i]^V[b][i]);
 const i=a%4,j=b%4;F[i][j]=F[j][i]=Math.min(F[i][j],d);
}
if(F[0][2]!==136722||F[1][3]!==136722)throw Error("opposite-pair demand");
if(K.length!==204||new Set(K).size!==204||A.some(k=>!K.includes(k)))throw Error("inventory");
const mask=new Uint32Array(79);for(const k of K)mask[k>>5]|=1<<(k&31);
let min=Infinity;const mins=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let a=0;a<U.length;a++)for(let b=a+1;b<U.length;b++){
 const need=target-F[a%4][b%4];if(need<=0)continue;
 let c=0;for(let i=0;i<mask.length;i++)c+=pop((U[a][i]^U[b][i])&mask[i]);
 min=Math.min(min,c-need);mins[a%4][b%4]=mins[b%4][a%4]=Math.min(mins[a%4][b%4],c);if(c<need)throw Error(JSON.stringify({a,b,c,need}));
}

if(min<0)throw Error('quotient distance');


```


### Wider local moves also stall on these seven banks

The [six 204-slot repairs found from the 205 seed](https://github.com/eliottcassidy2000/math/blob/4ee53829e3429a75a7aa16f3ec8b18be353e04df/research/fermat_mixed_endpoint_204_slots_exact_local_repair_20261214.md) and the distinct three-for-two 204-slot repair above are all locally terminal under **three deletions and two additions**. This is an exhaustive check of those seven named banks, not a census of all 204-slot banks. The six previous banks also have no two-out/one-in reduction; the new 204-slot bank separately has none (50 distance-79 opposite pairs and 140 at distance 79 or 80).

For each deletion triple, reject if an opposite pair at distance 79 loses all three separations. From the remaining near pairs, construct two bitsets: rows that both added columns must hit, and rows at least one must hit. Intersect actual slot footprints with the first set before testing pairs against the second. Rows of initial distance at least 82 cannot block a three-deletion move. Adjacent minima are at least 69, so they cannot constrain these moves either. The [standalone C++ replay](https://github.com/eliottcassidy2000/math/blob/98d9f74bff4e2fdda263d9ee966fe73389f88e6b/04-computation/fermat_endpoint_small_three_out_two_in_20261214.cpp) uses seed indices 0 through 5 for the published two-for-one witnesses and index 6 for the independent bank above. Their counts of deletion triples passing the first test are 73,366; 60,877; 47,814; 89,733; 80,875; 62,559; and 55,184. No triple admits a valid pair of added raw slots. As in the [large-bank exchange problem](https://github.com/eliottcassidy2000/math/blob/14ae7505dd18f281738f9b15e453d5418a9865e5/research/fermat_phase_capacity_two_all_optimal_64_banks_20261214.md), a local minimum directs the next search to sideways steps or higher-arity replacements, not to a global lower bound.
