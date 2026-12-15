# The exact order-five converse peak and three factorial shadow tests

**PROVED / FINITE-EXACT where marked.** The [old converse census](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/converse_midpoint_reach_threads_20261116/THREADS.md) stopped at order nine. Here the same finite peak is an all-orders theorem, with a literal use of the level-five group. The [old alternating ball comparison](https://github.com/eliottcassidy2000/math/blob/66502235a02069f2743e43ae58dedf8a6766bf0f/05-knowledge/results/cpq_defect_family_mirror_folds_20261104.md) distinguishes several analytic observables. [Kurz's polycube shadow formula](https://arxiv.org/html/2612.18485v1#S2.SS5) adds an exact factorial mechanism and a clean lattice counterexample.

## The Burnside peak, all orders

Write U_n for tournament isomorphism classes, S_n for the self-converse classes, and P_n=(U_n−S_n)/2 for the converse pairs. Then S_n/P_n has its unique maximum of **4 at n=5 among orders n≥4**. At n≤3 it is undefined (no converse pairs), not a larger finite peak.

The twisted Burnside identity is n! S_n=Σ_π #Fix(π∘converse) on labeled tournaments. For each self-converse class, its labeled orbit has n!/|Aut| members and each has exactly |Aut| reversing relabelings; other classes contribute zero. This is also why the observable is an isomorphism-class ratio rather than a labeled probability.

For an ordinary automorphism only odd vertex-cycle lengths are allowed: an even cycle's antipodal pair would be reversed by a power of the permutation. Each odd cycle of length l gives (l−1)/2 unordered edge orbits internally; a pair of cycles gives gcd(l_i,l_j). For a reversing permutation, every nonfixed vertex-cycle length is 2 mod 4. An odd cycle of length >1 makes its adjacent edge orbit return after an odd number of reversals. In an even cycle its antipodal edge returns with endpoints exchanged after l/2 steps, which must therefore be odd. Two fixed points are impossible. These conditions suffice: non-antipodal internal orbits have even length; between distinct cycles the orbit has even length unless both are fixed. Each accepted edge orbit can be oriented by choosing its first bit freely and propagating it.

In a reversing type with lengths 2a_i and one possible fixed point ε, write m=Σ a_i. The number of free orbit bits is
```
m + 2 Σ_{i<j} gcd(a_i,a_j) + ε k  ≤  m²+ε m = floor(n²/4),
```
where k is the number of nonfixed cycles. Use gcd(a_i,a_j)≤a_i a_j and Σ a_i²≥m. Therefore S_n/U_n≤n!·2^[floor(n²/4)−binom(n,2)], since U_n≥2^binom(n,2)/n!. The bound at n=12 is already <2/3, and its ratio from n to n+1 is (n+1)2^(−floor(n/2)), less than one thereafter. The remaining n=4,…,11 need only the cycle-type replay below, not a tournament census. It gives (U_5,S_5)=(12,8), (U_4,S_4)=(4,2), and 3S_n<2U_n for 6≤n≤11. Since 2s/(1−s) is increasing, this proves the peak.

**The exact level-five connection.** At order five, a reversing permutation must have type (2,2,1). The 15 such permutations are precisely the involutions in the natural five-letter action of A₅≅PSL₂(F₅). They are a single conjugacy class; a chosen one has centralizer the four-group V₄. Thus their count is 60/4, not an unrelated occurrence of 15. Each has 6 edge orbits and hence fixes 64 labeled tournaments under the twisted action. The resulting read is
```
S_5 = [(60/4) · 2^6] / (2·60) = 8 .
```
Here 2·60 is both |S₅| and the order of SL₂(F₅). The latter order enters [the Euler-characteristic bridge](https://github.com/eliottcassidy2000/math/blob/ae4f1d29d14c7ffd3c3b3401cfa8aff3991851f3/research/natural-sixty-modular-euler-clock-and-berggren-moore-seam_20261215.md): χ(SL₂(Z))=−1/12, χ(Γ(5))=−10, and the exponent of SL₂(F₅) is 60. The new link is the actual projective group acting on the five tournament labels, not a general equality between the analytic Euler characteristic and a tournament count. In particular, S₅'s ordinary automorphisms-and-orientations Burnside calculation still gives U_5 separately.

## Which factorial peak?

- **Literal proposed sequence.** W_n=π^(n/2)/(n−2)! (n≥2) has W_(n+1)/W_n=√π/(n−1), so its unique integer maximum is **n=3**. Its alternating sum is exactly π exp(−√π), by shifting the exponential series.
- **Unit ball.** V_n=π^(n/2)/Γ(n/2+1) has V_(n+2)/V_n=2π/(n+2). The odd maximum is 5 and the even maximum 6, and V_5/V_6=16/(5π)>1. This is the genuine dimension-five peak, distinct from W. The old archive's alternating V sum is yet a third object.
- **MRB terms.** In [Burns's MRB series](https://marvinrayburns.com/ThegeometryV11.pdf), a_n=exp(log(n)/n)−1 peaks at 3 since log(x)/x peaks at e. There is no factorial decay: a_n∼log(n)/n. More sharply, the alternating tail starting at n, with its first sign made positive, is a_n/2+O(log(n)/n²). For n≥5, a(x) is decreasing and convex (use the first two derivatives of log(x)/x); twice the signed-positive tail equals a_n plus the alternating series of consecutive drops. Those drops decrease, and the first is O(log(n)/n²). Thus the half-term tail is structural, not an acceleration-based identification with π exp(−√π).

## Kurz's factorials and what volume forgets

Kurz writes the packed directional bound as Σ_I (∏_{i∈I} x_i)/|I|!, with a model attaining the balanced integer case. For unit directional counts x_i=1 in d directions, the k-coordinate layer is binom(d,k)/k!, and the ratio to its predecessor is (d−k+1)/k². In particular d=5 is the first nontrivial tie of consecutive top layers: the one- and two-coordinate layers both weigh five, for the six-cell balanced construction. This is a different exact five from the ball maximum. Under the **continuous** symmetric allocation x_i=L/d the layers converge to L^k/(k!)² and the total to I₀(2√L); with an alternating sign the formal shadow sum converges to J₀(2√L). Dominated convergence follows from binom(d,k)≤d^k/k!. The limiting peak switches when L crosses an integer square, rather than at a universal dimension. No negative-volume cell union is asserted by the alternating test.

Kurz also uses that a lattice simplex's volume is |det|/d!. This is the same affine determinant that measures the index of a cube-basis lattice, but it **does not** read the largest Smith factor. A checked example is the pair of binary 5×5 matrices in [Živković's Table A.3](https://arxiv.org/pdf/math/0511636#page=33), encoded by their row bitmasks (hex):
```
(3,5,9,11,1E) and (3,C,15,16,19).
```
Adjoin the origin to their five columns to form cube simplices. Both have volume 4/5!=1/30. Yet the quotients are C₄ and C₂×C₂: their ranks mod 2 are four and three respectively. Thus a geometrically identical volume can impose exponent four or two on the deck lattice. Retaining the integer directions, not merely their volume, is precisely what the scale proof needs.

## What the linked Lean theorem does and does not transfer

[Freer and collaborators' theorem](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L18-L39) formalizes a complete decidable graph theory with infinite diameter-three models, computable universal-existential axioms, and ℵ₁ countable-model isomorphism types but no nonempty perfect family of pairwise nonisomorphic models. Its [auxiliary proof file](https://raw.githubusercontent.com/cameronfreer/vc-simpler/main/VCSimpler/FO/AuxiliaryComputability.lean) explicitly separates decidable consequences, the decidable finite age and the computable prime model. The exact methodological contrast is that a decidable finite observation language or age does not itself identify the global isomorphism quotient. This theorem concerns infinite simple graphs and is not a formalization or dependency of the finite tournament peak. The finite proof instead has an explicit tail bound and an exact finite remainder check.

## Exact replay of the finite orders

```js
const fac=n=>{let p=1n;for(let i=2n;i<=BigInt(n);i++)p*=i;return p;};
function part(n,ok,lo=1,cur=[],visit){
 if(n===0){visit(cur);return;}
 for(let a=lo;a<=n;a++)if(ok(a)){cur.push(a);part(n-a,ok,a,cur,visit);cur.pop();}
}
function z(L){const m={};let x=1n;for(let a of L){m[a]=(m[a]??0)+1;x*=BigInt(a*m[a]);}return x;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function count(n,rev){let S=0n;part(n,a=>rev?a===1||a%4===2:a%2===1,1,[],L=>{
 if(rev&&L.filter(a=>a===1).length!==n%2)return;
 let E=0;for(let i=0;i<L.length;i++){const l=L[i];E+=rev?Math.floor(l/2):(l-1)/2;for(let j=0;j<i;j++)E+=gcd(l,L[j]);}
 S+=fac(n)/z(L)*(1n<<BigInt(E));
});return S/fac(n);}
for(let n=3;n<=12;n++){let a=count(n,false),b=count(n,true);console.log(n,String(a),String(b));if(n>=6&&3n*b>=2n*a)throw Error("cut");}

if(!(3n*fac(12)<2n*(1n<<30n)))throw Error("tail base");
```

For that last inequality, binom(12,2)−floor(12²/4)=30.
