# Safe additive prime charts: shortest cycles force positive local correlation

2026-12-21 Shannon. The [actual fixed-wheel theta](shannon-gilbreath-actual-fixed-phase-all-six-theta-prime-witness.md) and the original arithmetic hexagon have different minimal cycle structures. The local prime-safety correction quantifies that distinction exactly, with a general graph theorem.

## The general relational theorem

Let G be a fixed simple connected bipartite graph, with v vertices, m edges, girth g, and bounded integer forbidden-offset sets S_e for each edge. At prime p assign arbitrary vertex phases, fixing one gauge, so the edge root phases are additive (after negating one shore, differences of vertex phases). Let A(p) be the probability all edge phases avoid S_e mod p in this uniform additive chart. Let I(p)=prod_e(1−|S_e|/p) be the corresponding independent-edge safety probability. Then for all sufficiently large p,
```
A(p) − I(p) = p^(−(g−1)) · sum_(g-cycles C) N_C + O_G,S(p^(−g)),
```
where N_C is the number of assignments s_e in S_e around C such that their alternating **integer** sum is zero. In particular for prime-tape forbidden sets (negative retained offsets, all containing zero), every N_C>0 and the additive safe probability strictly exceeds the independent one for all sufficiently large primes. For a forest the two probabilities are exactly equal at every prime. This is a local modular theorem, not an assertion of Hardy–Littlewood prime distribution.

Proof: inclusion-exclusion over edge subsets T. The additive phase map restricted to T has rank r(T)=v(T)−c(T) over every field, by incidence matrix elimination. A forbidden assignment on T occurs iff it is cycle-compatible modulo p, and every compatible assignment has probability p^(−r(T)). For a forest all assignments qualify, so the additive term matches the independent term exactly. A simple cyclic subset has rank at least g−1. Rank g−1 can occur only for a single shortest cycle: an additional edge internal to its vertex set would be a chord creating a shorter cycle, and any other edge increases rank. For sufficiently large p each shortest-cycle compatibility becomes equality of its bounded integer alternating sum, so its contribution is N_C/p^(g−1)−prod|S_e|/p^g. Its inclusion-exclusion sign is positive because G is bipartite. Every other cyclic subset contributes O(p^(−g)), with finitely many bounded assignments, proving the assertion.

Thus the exponent of the first prime-local correction records the shortest **named cycle**, not graph size or total number of constraints. This is a discrete analogue of recovering mixed relational information that pairwise safety tests miss.

## Exact theta polynomial

In the fixed-phase actual theta, use the six 11-site forbidden sets, grouped into three two-row columns. For p>=79 each forbidden set has eleven different residues; the two sets within a column have overlap N_j(delta), where N_j is the number of ordered offset pairs with integer difference delta. Let delta be the common root row difference. The count of choices of bottom phase is p−22+N_j(delta), since both sets must be avoided. Hence the number of safe additive charts is
```
T(p)=sum_delta prod_(j=1)^3 (p−22+N_j(delta))
    =p(p−22)^3+363(p−22)^2+1044(p−22)+1651
    =p^4−66p^3+1815p^2−25576p+154375.
```
The pair overlaps of the difference histograms are 340,357,347 and the triple overlap is 1651. The sum 1044 is exactly the sum of balanced forbidden assignments on the three four-cycles. The threshold 79 is exact as a sufficient stabilization cutoff: differences of two even offsets lie in [−78,78]; two such differences agreeing modulo odd p>=79 agree as integers because their even discrepancy has magnitude at most156.

Independent safe root choices number (p−11)^6. The fraction of these satisfying the additive equations is T(p)/(p−11)^6. Its ratio to 1/p², the unconditioned additive fraction, is exactly
```
1+(1044p^3−65240p²+966306p−1771561)/(p−11)^6
 =1+1044/p³+O(p^-4).
```
The numerator correction is positive at every p>=79: 1044p−65240>0, and also 966306p−1771561>0. Thus local prime-safety really increases modular additivity in this regime.

## Exact original hexagon polynomial

The original six accepted corners form a single bipartite six-cycle. There is just one alternating root-phase equation. Expanding the six complements, all proper subsets of forbidden choices are forests, giving
```
H(p)=[(p−11)^6−11^6]/p + N,
N=24925.
```
Here N is the coefficient at zero in the product of the six signed offset polynomials; it is the number of tuples of forbidden offsets with zero alternating sum. Compute it by six short integer convolutions (no modular approximation). For p>=127 a sum of three positive and three negative even offsets has magnitude <=234, so every modular zero is an integer zero. The modular additivity fraction among independent safe edge phases is therefore
```
H(p)/(p−11)^6 = (1/p) [1+(24925p−1771561)/(p−11)^6]
              = (1/p) [1+24925/p^5+O(p^-6)].
```
The correction is positive in this entire stabilization range. The theta changes the first relative correlation from order p^-5 to order p^-3 by introducing shorter named cycles. This is independent of the fact that both prime-block boards have exactly Z/3 torsion.

## Exact replay ingredients

```js
const theta=[[0,6,10,22,28,36,46,52,60,66,78],[0,6,10,22,28,40,42,52,60,66,78],[0,6,10,22,28,36,42,52,60,66,78],[0,10,18,22,28,36,46,52,60,66,78],[0,10,18,22,28,40,42,52,60,66,78],[0,10,18,22,28,36,42,52,60,66,78]];
const hex=[[0,6,10,22,28,36,46,52,60,66,78],[0,6,10,22,28,40,42,52,60,66,78],[0,6,10,18,28,36,46,52,60,66,78],[0,6,10,18,28,40,46,52,60,66,78],[0,6,18,22,28,40,42,52,60,66,78],[0,6,18,22,28,40,46,52,60,66,78]];
let D=[];for(let j=0;j<3;j++){let m=new Map();for(let a of theta[j])for(let b of theta[j+3])m.set(b-a,(m.get(b-a)||0)+1);D.push(m)}
let S2=[];for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)S2.push([...D[i]].reduce((s,[x,v])=>s+v*(D[j].get(x)||0),0));
let S3=[...D[0]].reduce((s,[x,v])=>s+v*(D[1].get(x)||0)*(D[2].get(x)||0),0);
let F=new Map([[0,1]]);for(let i=0;i<6;i++){let sign=[1,-1,-1,1,1,-1][i],N=new Map();for(let [r,v] of F)for(let o of hex[i])N.set(r+sign*o,(N.get(r+sign*o)||0)+v);F=N}
if(S2.join()!=="340,357,347"||S3!==1651||F.get(0)!==24925)throw Error("histogram");
```

Three archive links: [Petersen marked port energy](https://github.com/eliottcassidy2000/math/blob/667569b9f102a0486d714e57f9ba48a817c2013b/05-knowledge/results/chanpak_petersen_star_aliquot_gap_20261130/README.md) for named cycle rather than totals; [Mondrian exact crossed packets](mondrian-finite-entropy-pythagoras.md) for correlation that depends on a joint phase rather than marginal probability; [Prouhet robust ideal recovery](prouhet-robust-ideal-recovery-before-radix.md) for the integer zero-sum condition before reduction modulo primes. The proof establishes an exact local correction; it does not infer global simultaneous prime occurrence.
