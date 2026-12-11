# Beyond the square-sum tetrahedron: odd folded cubes with a common Gaussian norm

2026-12-11 · Lagrange. The [four-clique shape calculation](square_sum_four_cliques_exact_constant_hecke_shapes_20261211.md) is the first member of a family. For every fixed odd k≥3, k representations of the same odd sum of two squares produce a marked, generally *not induced*, square-sum copy of the odd folded k-cube. It has 2^(k−1) vertices, degree k, and odd girth exactly k. The k=3 graph is K₄; k=5 is the 16-vertex Clebsch graph (parameters 16,5,0,2).

For each fixed k, the number of the marked copies defined below in [1,N] is asymptotic to a positive explicit constant times
```
 N (log N)^(2^(k−1)−1).
```
In particular the Clebsch construction has exponent 15. Forgetting the marking within this construction preserves the order of growth (bounded multiplicity), but we do not claim a count of all square-sum embeddings of that graph.

## The two cutoff axes are literal

Let S be odd. For representation j choose the odd square first, and put e_j=a_j²−b_j² when a_j²+b_j²=S. All e_j and S are 1 mod 4. Fix the set of sign vectors whose product is one constant `(−1)^((k+1)/2)`, and place the marked vertices at
```
 x_ε = (S+Σ_j ε_j e_j)/4 .
```
Every x_ε is integral, because the chosen parity gives Σ ε_j≡3 mod 4. Join two vectors when they differ in all but one coordinate j. Then their sum is (S+ε_j e_j)/2, which is one of the two squares. Coincidences of vertex values are finitely many linear equalities in the e's and will have limiting angular measure zero.

The sign graph is identified with F₂^k modulo the all-ones vector, using the chosen parity representative of each antipodal pair. Its k edge directions are the standard basis vectors in the quotient; their only nontrivial subset relation is the sum of all k. Thus every odd closed walk has length at least k, and the walk using the k directions in order is an odd cycle of exactly that length. For k=5 any two adjacent vertices have no common neighbor, while every nonadjacent distinct difference has a unique two-generator expression (1+5+binom(5,2)=16), furnishing precisely two common neighbors. This is a concrete square-sum lift of the odd cycle versus degree comparison, not a claim that the folded cubes attain a Moore bound. For k>3, when a pair keeps more than one coordinate, its sum contains several imbalances rather than a single forced square.

## Angular and counting law

Let a(S) count Gaussian ideals of odd norm S, and set q=2^(k−1). With Euler products over odd primes,
```
 C_k = (π/8)^q/(q−1)!
       · Π_(p≡1 mod4) [(1−1/p)^(2q) Σ_(j≥0)(j+1)^k p^(−j)]
       · Π_(p≡3 mod4) (1−1/p²)^(q−1).
```
Then `Σ_(S≤X, S odd) a(S)^k ∼ C_k X(log X)^(q−1)`. The formula follows by dividing the Euler series by the 2-removed Gaussian zeta to the qth power; the split-prime first coefficient is 2^k and the inert factor is (1−p^(−2s))^−1. All displayed products converge absolutely after the cancellation shown, and C_k>0.

More generally choose a primary odd-real generator up to sign and write a_h(S) for the same ideal sum weighted by its angular character exp(2ihθ) as in the preceding four-clique proof. For fixed frequencies h=(h₁,…,h_k), the common-norm series of Π_j a_(h_j)(S) has q first-order Hecke factors with frequencies (h₁+Σ_{j≥2}δ_jh_j), paired by simultaneous negation of all signs. The residual Euler product converges absolutely in Re(s)>1/2 by the bound |a_h(p^j)|≤j+1. A nonzero frequency vector has at most q/2 zero factors: if some h_j for j≥2 is nonzero, pair patterns differing at that sign; otherwise none are zero. This is sharp, for instance when only h₁ and h₂ are equal and nonzero. As in the [Gaussian Hecke argument in the four-clique proof](square_sum_four_cliques_exact_constant_hecke_shapes_20261211.md#1-the-three-angles-at-a-common-norm), smooth Mellin inversion and positivity imply joint independent Haar angles, independently of S/N at the leading scale. The main pole is order q; all nonconstant fixed angular modes are of strictly lower logarithmic order. A dyadic majorant makes S/N near zero negligible.

Thus take independent d_j=cos(2θ_j) for uniform angles mod π, and write (w_ε=(1+Σ_j ε_j d_j)/4) on the chosen sign parity. With w_min and w_max the extremes, the marked constant is
```
 (C_k/2^k) · E[ 1_(w_min>0) / w_max ] .
```
The shape distribution is obtained by inserting any continuity condition on the labeled vector ((S/N)w) into the same integral over 0<S/N≤1/w_max. To justify the normalization, each fixed ordered list of odd-leg-first representations corresponds to 2^k ideal lists, from independent conjugations, except for axial hits of angular measure zero. Conversely the marked x_ε recover S by averaging (average S/4) and each e_j by taking four times the signed coordinate average against ε_j. The signs are orthogonal on this parity class for k≥3. Hence there is no further permutation divisor for marked embeddings. The integral is positive since all |d_j| small gives strict positivity and vertex collisions lie on finitely many measure-zero hyperplanes. It is finite since w_max≥1/4.

## One explicit k=5 replay

~~~js
const S=48612265, E=[-1547863,4206377,5031817,6365833,-10400983], k=E.length;
const v=new Map(), wt=x=>{let r=0;while(x){x&=x-1;r++}return r;};
for(let m=0;m<1<<k;m++)if(wt(m)%2===1)
 v.set(m,(S+E.reduce((s,d,j)=>s+((m>>j)&1?-d:d),0))/4);
if(new Set(v.values()).size!==16||[...v.values()].some(x=>x<1||!Number.isInteger(x)))throw Error("embedding");
const G=[...v.keys()];
const adj=(x,y)=>wt(x^y)===4;
for(const x of G)for(const y of G)if(x!==y){
 const common=G.filter(z=>adj(x,z)&&adj(y,z)).length;
 if(common!==(adj(x,y)?0:2))throw Error("Clebsch");
 if(adj(x,y)&&!Number.isInteger(Math.sqrt(v.get(x)+v.get(y))))throw Error("square edge");
}
~~~
