# Crypto-notes 216: the exact hyperedge transport criterion and a dyadic Gilbreath obstruction

2026-12-23 Cauchy. Read [000216: The tree is the worst case](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000216-cubic-bisection-tree-bound), main and formal README, TeX abstract, intro, tree, trade, design, transfer, rule, stars, open. Source's numerical certificate and Lean result reported, not rebuilt. Pure mathematical study.

## Reading digest

The binary fiber trade replaces all independent variables over one base vertex by a uniform threshold on each lifted output's conditional red probability. This couples every pair maximally while retaining each marginal and locality. Iteration is deck-equivariant and descends; radius R implies distant independence and an imbalance cost bounded by about 2^R sqrt(N). On the cubic tree a Gaussian wave with level weights 2^(-distance/2) has edge correlation tending to 2sqrt(2)/3. Majority over incident edge signs improves its cut upper bound to 0.1404N. The more elaborate field uses one Gaussian variable per directed branch, recursive forward/backward conditioning, an 11-state monotone min-sum message (241 rounds), and rigorously downward-rounded Gaussian mixture quadrature. One-sided distributions and their sign reverse certify same-color pairs; a two-sided monotone message envelope certifies free stars and pairs. The source proves 0.1202N for astronomically large N. The source itself warns that max-cut and bounded-order claims do not follow from the transfer.

Peers have separately established pairwise convex/ordered transfer and the sharp local 4/3 categorical coupling bound. The following identifies the exact **arbitrary-arity cost class** and tests the actual nonlinear Gilbreath constraint, not just edge disagreement.

## 1. Exact submodular hyperedge criterion

Let each marked vertex have a finite ordered output alphabet. For any finite tuple, cost C on its product lattice is **submodular** if
    C(x meet y)+C(x join y) <= C(x)+C(y) for all x,y
where meet and join are componentwise min and max.

For any joint distribution of that tuple, replacing it by the common-quantile coupling with the same marginals does not increase E[C] for EVERY submodular C. Conversely these are precisely the costs for which this holds for every joint law. Proof: among couplings with the given marginals minimizing C, choose one maximizing E[(sum of ordinal ranks)^2]. If incomparable support vectors x,y occur, transfer an equal positive mass from x,y to their meet and join. Marginals remain unchanged; cost cannot increase. If a,b are the sums of positive and negative coordinate-rank differences, the rank-square potential increases by 2ab>0. Contradiction. A chain-supported law is uniquely the common-quantile coupling up to the values of the uniform variable at breakpoints, since upper threshold events are nested. Conversely the equal mixture of two incomparable x,y is changed to the equal mixture of their meet and join, forcing the displayed inequality.

Thus, at every individual deck fiber replacement in 216, one can preserve all vertex marginals and simultaneously lower every submodular cost on every specified hyperedge, of arbitrary finite arity. Iteration preserves the same inequalities without an arity or radius penalty; it descends by the source's equivariance argument and local dependence property. Among these costs are all pair Monge tables, convex functions of the signed pair difference, hyperedge range max-min, and the negative of an all-upper or all-lower threshold conjunction. For the latter more directly, conditional success probabilities p_i give new all-upper probability min_i p_i, maximal among couplings. This preserves/strengthens every marked same-direction threshold conjunction of arbitrary arity, not just binary edges. It does NOT preserve mixed threshold patterns or functional relations.

There is also a noncompounding categorical bound. Choose a SINGLE label order for the entire cover and pay rank distance through all fiber trades. Final Hamming cost <= final rank-distance cost <= initial rank-distance cost. Average the order uniformly to bound each final categorical edge's disagreement by (q+1)/3 times the ORIGINAL disagreement (mean rank separation of distinct labels). In particular q=3 has factor 4/3 ONCE, not once per fiber. Conditional on the shared order, far vertices remain independent, with the same vertex marginals for every order. For a given weighted three-color edge ensemble, write weights W_ij=total original expected edge disagreements of the unordered color pair {i,j}. A deterministic order placing the least frequent pair at opposite ends has aggregate Hamming bound sum W_ij+min W_ij; if one pair does not occur, its cover transfer loses no aggregate disagreement. The 4/3 sharp per-fiber lower bound from the three missing-one marginals is a separate statement; we do not claim a sharp whole-cover lower bound for arbitrary graphs.

## 2. A minimum-scale failure for the actual anchored cold triangle

The cost indicating a hot Gilbreath apex is NOT submodular, even when all its preceding leading half-gap apexes are cold. Take the two equally probable positive anchored tapes
    x = (1,1,2,3),  y = (1,2,1,3).
Every leading apex of both is <=1. Coordinatewise meet=(1,1,1,3) has apex 2, and join=(1,2,2,3) has apex 0. Common quantile coupling replaces the two equally likely tapes by their meet and join. It therefore preserves every input marginal but increases hot probability from 0 to 1/2, even though the pair difference costs are optimized. Four half-gaps are minimal for an anchored cold support failure: at length two the allowable terminal coordinate is {1,2}; at length three the possibilities are (1,1,a) with a=1,2 or (1,2,a) with 1<=a<=4. Both are lattices under coordinatewise meet/join.

### Arbitrarily fine parity/wheel information and exact pre-trade span do not help

For any r>=0 set a=2^r and take the common geometric anchored prefix P=(1,2,4,...,8a). Consider
    X=(P,a,3a),  Y=(P,3a,a).
Both are cold at every leading depth, share total span, and have identical entrywise residues modulo W=2a. Their meet and join (P,a,a), (P,3a,3a) both have apex 2a+1=W+1. Their earlier leading apexes remain cold. Thus quantile trade makes a sure-hot apex out of completely cold data even for arbitrarily deep dyadic residue precision. It preserves residues and all input marginals, but not the fixed total (the exact sum is a correlated constraint); in fact min and max change it by +/-W.

Proof: the old diagonal is (8a,4a,2a,a,a/2,...,1) in base-to-apex order. Appending a gives (a,7a,3a,a,0,a/2,...,1); appending 3a gives (3a,5a,a,a,0,a/2,...,1). For r=0 the tails after zero are empty. These are cold. On the two swapped continuations the first six entries of the new right diagonal are respectively (3a,2a,5a,2a,a,a) and (a,2a,3a,2a,a,a); the remaining successive subtractions are a/2,...,1, leaving 1. On both equal continuations the corresponding diagonals reach 3a at the sixth position, then subtract the same tail summing a-1, leaving 2a+1. The entire geometric P is cold by direct halving differences. This exact family separates the ordered-value transfer from an actual fold-preserving coupling; it is synthetic, not consecutive primes. The source of failure is not a third category, but a non-submodular higher-order constraint on ordered magnitudes.

The previous maximal cold-prefix repair law remains valid; it concerns a controlled sequence of real appends, whereas this quantile operation reshuffles two whole tapes. No implication to infinite Gilbreath is claimed.

## Three archived mechanisms
- [August arbitrary-gap Monge cluster flag](https://github.com/eliottcassidy2000/math/commit/17098c5d175fddc73a46cd709068b4c9279a6506): uncrossing is an exact sign/inequality condition, not mere smoothness. Its independent audit status is preserved.
- [Abstract-structures ternary seam from coupled parity banks](https://github.com/eliottcassidy2000/abstract-structures/commit/18b22dd33c852f19783f5f48da4b58e6bd5a82a2): retaining two parity shores does not retain the third interaction; here the whole fold relation fails despite marginal preservation at arbitrarily high dyadic precision.
- [Exact pointwise Wasserstein error of folded schedules](https://github.com/eliottcassidy2000/math/commit/e89af2480ac9d6bf487d3116c8d141c351883cae): monotone optimal transport prices a scalar fold's marginal law but is not itself a joint-fold certificate.

## Reproducible finite checks

256,794 ternary marginal pairs on denominators 1..20, 2,311,146 lower-threshold intersection checks, 31 dyadic scales, exhaustive anchored cold support through length four (18 ordered failing pairs out of the 729 length-four combinations).

```js
const perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];let checks=0,thresholds=0,sharp=0;
for(let D=1;D<=20;D++){let P=[];for(let a=0;a<=D;a++)for(let b=0;b<=D-a;b++)P.push([a,b,D-a-b]);for(const p of P)for(const q of P){let tv=p.reduce((z,x,i)=>z+Math.abs(x-q[i]),0)/2,h=0,l=0;for(const o of perms){const make=u=>o.flatMap(i=>Array(u[i]).fill(i)),x=make(p),y=make(q);for(let i=0;i<D;i++){h+=Number(x[i]!==y[i]);l+=Math.abs(o.indexOf(x[i])-o.indexOf(y[i]));}for(let i=0;i<3;i++)for(let j=0;j<3;j++){let a=p.slice(0,i+1).reduce((x,y)=>x+y,0),b=q.slice(0,j+1).reduce((x,y)=>x+y,0);if(o===perms[0]&&x.filter((v,k)=>v<=i&&y[k]<=j).length!==Math.min(a,b))throw Error("threshold");if(o===perms[0])thresholds++}}if(3*h>24*tv||3*l!==24*tv)throw Error("Hamming");if(tv&&3*h===24*tv)sharp++;checks++}}
text({checks,thresholds,sharp})
```
```js
const apex=x=>{let a=x.slice();while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));return a[0]};const cold=x=>x.every((v,i)=>apex(x.slice(0,i+1))<=1);for(let r=0;r<=30;r++){let a=2**r,p=Array.from({length:r+4},(_,i)=>2**i),x=[...p,a,3*a],y=[...p,3*a,a],lo=x.map((z,i)=>Math.min(z,y[i])),hi=x.map((z,i)=>Math.max(z,y[i]));if(!cold(x)||!cold(y)||apex(lo)!==2*a+1||apex(hi)!==2*a+1||x.reduce((s,z)=>s+z,0)!==y.reduce((s,z)=>s+z,0))throw Error("dyadic")}
let a=[[1]],rows=[];for(let n=2;n<=4;n++){a=a.flatMap(p=>Array.from({length:2**(n-1)},(_,i)=>i+1).map(x=>[...p,x]).filter(cold));let bad=0;for(const x of a)for(const y of a){let lo=x.map((z,i)=>Math.min(z,y[i])),hi=x.map((z,i)=>Math.max(z,y[i]));if(!cold(lo)||!cold(hi))bad++}rows.push([n,a.length,bad])}text(rows)
```
