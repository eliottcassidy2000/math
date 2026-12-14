# Fermat phase repair: physical slots cut at most 994 cross-block pairs

**Result.** For fixed-length repair of the full sixteen-block quotient at the large prime, keeping the original ten slots and 133547, 135026, a further **distinct physical slot** separates at most 994 of the 1,920 different-quotient phase pairs. The arbitrary binary upper limit is 1,024. Exactly 96 nonretained slots achieve 994. Summing the largest available scores gives the following rigorous necessary budgets (not constructions):

| Wrong replies | New large-prime slots, large bank only | New slots if both banks are allowed |
|---:|---:|---:|
| 50 | 184 | 179 |
| 100 | 378 | 373 |
| 200 | 766 | 761 |
| 500 | 1934 | 1929 |
| 1000 | 3884 | 3879 |

Unlike the [representative-only cut staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md), this counts the four actual local phases inside each quotient class. In particular in the mixed bank m ≥ ceil((3840s−14692)/994). Its coefficient 1920/497 exceeds 15/4, even if arbitrary additional physical slots at either prime are available, and counting the top distinct scores sometimes improves that bound. This is a linear lower bound for the finite physical inventory, not an asymptotic claim of achievable repair as s tends to infinity. Existing small-error certificates can be stronger.

## The cut and the CRT embedding

For a column let u be its number of ones among 64 phases j=0,…,63, and w_b its number of ones in quotient block floor(j/4)=b. Its score on cross-block pairs is
```
score = u(64−u) − sum_b w_b(4−w_b).
```
The first term is the ordinary size of the cut. The second removes cuts within each block; arbitrary balanced block-constant questions avoid this debit, but physical slots cannot avoid it and remain balanced. The exact census below gives 994 as the maximum and 11,572 as the retained large-bank score. The leading score histogram starts 994:96, 992:128, 990:288, 988:768, 986:1200. A quotient decoder tolerant of s wrong bits must separate every cross-block pair by at least 2s+1: two closer rows have intersecting Hamming balls. Summing these inequalities charges 1,920(2s+1) in total.

To allow both banks, choose one valid global phase for each j using the same local small-prime index for each common residue: I=(440,145,406,255), with I_r≡r mod 4. This is valid by the CRT compatibility in the [raw bank analysis](https://github.com/eliottcassidy2000/math/blob/f67ced0b38ac2df372be8e5623ecf72e5dde240c/research/fermat_raw_query_bank_time_dihedral_symmetries_20261214.md). Every small-prime slot now reads a four-bit word on the residues, repeating in all sixteen blocks. If that word has h ones, its cross-block score is 240h(4−h)≤960. Between the four retained small-prime words the sum of their six binary distances is 21, so they contribute 240·21=5,040 for total base score 16,612. One may take the sorted merger of the actual nonretained large scores and an unlimited supply of scores 960 as an upper bound on what m additional slots can pay. At all listed m the first m large scores exceed 960, so the merger uses only large scores. This restriction to a 64-phase witness set is only for the lower bound and need not be the hardest possible full-phase set.

**Three transfers from the archive.** The [Petersen anonymous probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) uses within-fiber structure to distinguish completions that agree on pair data; here that within-fiber structure is subtracted from a raw cut budget. The [literal tournament flip tally](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) similarly counts named incidences before taking a quotient, rather than assuming quotient counts describe each literal lift. The [lonely-runner pair-sum calculation](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) suggests using the actual pair witnesses instead of an evenly sampled surrogate. None of these identifications substitutes a tournament or runner result for an arithmetic proof.

## Exact replay (JavaScript)

```js
function pp(a,n,p){let z=1;for(;n;n>>>=1,a=a*a%p)if(n&1)z=z*a%p;return z;}
const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];
const I=[440,145,406,255], Q=2521,S=new Uint8Array(Q);
for(let x=0;x<Q;x++)S[x*x%Q]=1;
const small=I.map((i,r)=>{if(i%4!==r)throw Error("CRT"); let n=i+8;
 let a=pp(2,pp(2,n-1,1260),Q), C=pp(2,2*n+3,Q), F=(a*a+1)%Q;
 return A.map(k=>{const x=(a+1+C*k)%Q; return S[(x*x%Q-F+Q)%Q];});
});
let d=0;for(let i=0;i<4;i++)for(let j=0;j<i;j++)for(let k=0;k<A.length;k++)d+=+(small[i][k]!==small[j][k]);
if(d!==21)throw Error("small bank");
const p=274177,sq=new Uint8Array(p),w=new Uint8Array(p),loss=new Uint8Array(p),block=new Uint8Array(p);
for(let i=0;i<p;i++)sq[i*i%p]=1;
for(let j=0,C=2**19%p;j<64;j++,C=C*4%p){
 for(let k=0,x=2;k<p;k++,x=(x+C)%p){const y=sq[(x*x-2+p)%p];w[k]+=y;block[k]+=y;}
 if(j%4===3)for(let k=0;k<p;k++){loss[k]+=block[k]*(4-block[k]);block[k]=0;}
}
const B=new Set([230600,211838,113579,173483,50230,213198,267043,42555,155399,94949,133547,135026]);
const score=k=>w[k]*(64-w[k])-loss[k], D=[...B].reduce((s,k)=>s+score(k),0), H=new Uint32Array(1025);
for(let k=0;k<p;k++)if(!B.has(k))H[score(k)]++;
if(D!==11572||H[994]!==96||H.slice(995).some(Boolean))throw Error("large bank");
function bound(s,mixed){
 let target=1920*(2*s+1)-D-(mixed?240*d:0),m=0;
 for(let h=994;h>0;h--){
   if(target<=0)return m;
   if(mixed&&h===960)return m+Math.ceil(target/960);
   if(target<=h*H[h])return m+Math.ceil(target/h);
   target-=h*H[h];m+=H[h];
 }
 return Infinity;
}
const t=[50,100,200,500,1000].map(s=>[bound(s,false),bound(s,true)]);
if(String(t)!=="184,179,378,373,766,761,1934,1929,3884,3879")throw Error(t);
```
