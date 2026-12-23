# Six-vertex dual tournament score list theorem: all 56 classes

Cyclic 26/223 · 000214. Read [List 1-2-3 source](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture/tex/forms.tex), intro, repeated-row idea, residue explanation, forms, proof/geometry and open problems. This extends [Gauss's dual-score census](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/gauss-cycle-214-dual-tournament-score-lists.md) from n≤5 to n=6, with signs and an independent isomorphism enumeration.

Theorem (finite exhaustive). Every six-vertex tournament, given arbitrary real vertex offsets separately in the outgoing and incoming views and arbitrary lists of three distinct real weights on each arc, admits a single weighting with all six outgoing scores distinct and all six incoming scores distinct. Three is optimal even at order six.

Proof. For n vertices set m=binom(n,2), Δ(O)=∏_{i<j}(O_j−O_i), Δ(I) similarly. The unique total-degree-2m monomial fitting individual degree bounds two is ∏_e y_e². Gauss's determinant expansion gives its coefficient as
C=[∏_{j=0}^{n−1}(j!)²]/2^m · S(T),
S(T)=Σ_{k_e∈{0,1,2}} sign(R)sign(S) 2^(number of k_e=1),
where R_u=Σ outgoing k_e and S_v=Σ incoming (2−k_e); sign is zero unless its vector is a permutation of 0,...,n−1. Vertex offsets only contribute lower-degree terms. Relabeling vertices multiplies BOTH Vandermondes by the same sign, so S(T) is invariant under isomorphism; reversing every arc swaps the two Vandermondes, so converse preserves it too.

Enumerate isomorphism classes independently: start with one order-one tournament, adjoin one vertex with every possible incidence vector and retain the new orientation if its key is not in the union of previous relabeling orbits; then insert ALL its relabelings. This induction exhausts every labelled tournament, since deleting one vertex is covered inductively. Counts at n=2,3,4,5,6,7 are 1,2,4,12,56,456.

For n=6 every one of the 56 sums is strictly negative (m=15). The absolute-value histogram is
```
{"720":1,"840":2,"912":2,"1008":1,"1080":4,"1200":5,"1440":4,"1536":2,"1680":2,"1704":2,"1776":1,"2016":4,"2088":2,"2160":10,"2520":1,"2592":2,"2640":2,"2880":1,"3600":3,"4320":3,"5160":1,"8640":1}
```
Minimum 720 (representative 0, transitive), maximum 8640 (representative 2196; lexicographic pairs, bit1 means lower→higher). The 56 representatives are
```
[0,16,256,272,2048,2064,2304,2320,8192,8208,8448,8464,10256,16400,16640,16656,18432,18448,24592,24832,26640,264,280,2056,2072,2312,8216,8456,8472,10264,16648,16664,18440,18456,24840,24856,2176,2192,2432,8336,8592,16784,18560,18576,24976,408,2200,8344,10392,18568,18584,27664,12552,12568,28936,2196]
```
759,222 surviving permutation pairs/assignments were summed (unweighted count of leaves). All arithmetic fits exactly in IEEE integer range since weighted sum of absolute terms ≤4^15=2^30. The nonzero coefficient and Combinatorial Nullstellensatz give the theorem. For necessity of three, put a directed triangle at a terminal shore of the tournament, with every other vertex pointing toward it. Its vertices each have only one outgoing arc; identical two-lists and identical outgoing offsets cannot give three distinct outgoing values.

Replay for the exact signed sum (the loops over outgoing tails close R early, and partial column capacities prune impossible assignments):
```js
function coeff(n,mask){let out=Array.from({length:n},()=>[]),ideg=Array(n).fill(0);for(let i=0,z=0;i<n;i++)for(let j=i+1;j<n;j++,z++){let [u,v]=mask>>z&1?[i,j]:[j,i];out[u].push(v);ideg[v]++}let order=Array.from({length:n},(_,i)=>i).sort((a,b)=>out[a].length-out[b].length),R=Array(n).fill(0),S=Array(n).fill(0),rem=ideg.slice(),sum=0,leaves=0;
function sign(x){let s=1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(x[i]>x[j])s=-s;return s}
let opts=order.map(u=>{let q=[];function gen(i,a,k,w){if(a>=n)return;if(i===out[u].length){q.push([a,k,w]);return}for(let z=0;z<3;z++)gen(i+1,a+z,k.concat(2-z),w*(z===1?2:1))}gen(0,0,[],1);return q});
function rec(i,used,w){if(i===n){sum+=sign(R)*sign(S)*w;leaves++;return}let u=order[i],vs=out[u];for(let v of vs)rem[v]--;for(let [a,k,wt] of opts[i]){if(used>>a&1)continue;let ok=true;for(let j=0;j<vs.length;j++){S[vs[j]]+=k[j];if(S[vs[j]]>=n)ok=false}if(ok){let done=0;for(let v=0;v<n;v++)if(rem[v]===0){if(done>>S[v]&1){ok=false;break}done|=1<<S[v]}if(ok){for(let v=0;v<n;v++)if(rem[v]>0){let good=false;for(let val=S[v];val<Math.min(n,S[v]+2*rem[v]+1);val++)if(!(done>>val&1)){good=true;break}if(!good){ok=false;break}}}}if(ok){R[u]=a;rec(i+1,used|1<<a,w*wt)}for(let j=0;j<vs.length;j++)S[vs[j]]-=k[j]}for(let v of vs)rem[v]++}
rec(0,0,1);return {sum,leaves}}
```
For independent enumeration use the recursive orbit process described above; all 56 keys additionally listed. Smaller-order histograms agree with Gauss's prior labelled counts after accounting for automorphism orbit sizes. The n=7 orbit representatives were generated but the expensive coefficient scan was not completed; no n=7 certificate asserted.

## Three archive mechanisms
- [THM-1805: Vandermonde is a signed tournament sum](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/01-canon/theorems/THM-1805-the-vandermonde-is-a-signed-tournament-sum-intransitivity-cancels.md): signed interactions on the two score shores survive precisely where the paired permutation sum does not cancel.
- [Level-five cusps and tournament mirror coefficients](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/level-five-cusps-tournament-mirrors-and-ferrers-hull-coefficients.md): converse is an actual involution of the coefficient, not a separate state.
- [Hadamard signed tournament doubles and twisted necklace census](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/05-knowledge/results/hadamard_signed_tournament_doubles_twisted_necklace_census_20261212.md): independent orbit construction avoids counting labelled multiplicities as distinct shapes.

Shannon's newly proved signed score divergence two-list theorem is a different condition: a shared arc moves a difference along a positive Gram direction. Here it changes one outgoing and one incoming score, and separate products are needed. This shows the distinction at order 6 rather than treating signed and dual views as equivalent. Next frontier is whether (−1)^m S(T)>0 universally; no all-order claim.
