# At the mixed Fermat quotient ceiling, 162–218 small slots

Keep the same large bank as the [mixed ceiling proof](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md): omit exactly 0, 257, and 95373, and retain the original 21 mandatory small-prime slots. For correcting 68,400 wrong replies in the sixteen-class quotient, the optimum number of total small-prime slots is between **162 and 218** (between **141 and 197 additional**). This is a fixed bank for quotient decoding only. It does not preserve full-phase error correction at this budget.

The old 225-slot initial segment plus mandatory slots had 244 slots. Delete the following 26 from that union while keeping every mandatory slot:
```
0,9,11,28,52,56,62,96,102,109,118,121,123,130,148,160,162,171,174,184,195,205,210,214,220,221
```
The three exact minima of small-bank Hamming distance for positive local-index differences congruent to 1,2,3 modulo 4 are 75,81,77. They meet the required minima 45,81,45 from the large-bank witness. No required small contribution exists for equal residues. Thus the claim is certified by pair distances, not by the search used to find the deletions.

## Lower bound: two complete bipartite residue cuts

The large bank worst distance for residue difference two is 136720. For any pair of small labels with residues differing by two, choose large labels at that worst distance and translate both large labels by the same amount to align residues. With the specific two deleted large columns the worst need 81 can be attained with one residue pair of each parity, as the short check below confirms; this qualification matters because retaining a punctured bank can break rotation symmetry. Thus every small pair joining residue classes 0–2 or 1–3 must separate 81 times. There are 198450 such pairs.

A small column with counts w_0,…,w_3 of ones in the four size-315 residue classes separates exactly
```
315(w_0+w_1+w_2+w_3) − 2(w_0w_2+w_1w_3)
```
of these pairs. The mandatory 21 columns pay 2,084,381 of the required 16,074,450. The exact per-column maximum among the unused slots is 99,548; even 140 added slots pay at most 13,936,720, less than the missing 13,990,069. This is the [atlas cut principle](https://github.com/eliottcassidy2000/abstract-structures/blob/c9b74df255917cdd28911be4d0bcfc504a72e7f0/abstract-concepts/fermat-phase-quotient/physical-cross-block-cut-ledger.md) applied to two residue pairs rather than to all quotient classes. It does not optimize the remaining gap.

## Exact replay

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
const drop=new Set([0,9,11,28,52,56,62,96,102,109,118,121,123,130,148,160,162,171,174,184,195,205,210,214,220,221]), old=new Set(A);
const P=2521,Q=274177;
function rows(p,o,L){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:L},(_,i)=>bits(p,o,i+8,S));}
const U=rows(P,1260,1260),V=rows(Q,128,64);
const get=(a,k)=>(a[k>>5]>>>(k&31))&1;
const mins=[Infinity,Infinity];
for(let i=0;i<64;i++)for(let j=i+2;j<64;j+=4){
 let d=0;for(let r=0;r<V[i].length;r++)d+=pop(V[i][r]^V[j][r]);
 for(const k of [0,257,95373])d-=get(V[i],k)^get(V[j],k);
 mins[i&1]=Math.min(mins[i&1],d);
}
if(String(mins)!=="136720,136720")throw Error(mins);
let base=0,M=0;for(let k=0;k<P;k++){
 let w=[0,0,0,0];for(let i=0;i<U.length;i++)w[i%4]+=get(U[i],k);
 const z=315*w.reduce((a,b)=>a+b,0)-2*(w[0]*w[2]+w[1]*w[3]);
 if(old.has(k))base+=z;else M=Math.max(M,z);
}
if(base!==2084381||M!==99548||Math.ceil((315*315*2*81-base)/M)!==141)throw Error("lower bound");
const K=[...new Set([...A,...Array.from({length:225},(_,k)=>k)])].filter(k=>!drop.has(k));
if(K.length!==218||A.some(k=>!K.includes(k)))throw Error("mandatory");
const mask=new Uint32Array(79);for(const k of K)mask[k>>5]|=1<<(k&31);
const m=[Infinity,Infinity,Infinity,Infinity];for(let i=0;i<U.length;i++)for(let j=i+1;j<U.length;j++){
 const r=(j-i)%4;if(!r)continue;let d=0;
 for(let b=0;b<mask.length;b++)d+=pop((U[i][b]^U[j][b])&mask[b]);
 m[r]=Math.min(m[r],d);
}
if(String(m.slice(1))!=="75,81,77")throw Error(m);
```

The [anonymous tetrahedral read](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) motivates explicitly identifying the groups an observer cannot distinguish. The [tournament flip ledger](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) keeps literal pair incidences before any density normalization; that is precisely the counting discipline used here. The [runner pair witness](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) similarly tests a finite boundary by checking the actual pair labels instead of using a grid proxy. These are structural connections, not reductions among the original problems.
