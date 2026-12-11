# Weighted sunflower clock layers encode set cover even with exact local matching polytopes

2026-12-11. Compare the [unweighted common-core formulas](https://github.com/eliottcassidy2000/math/commit/e9f21a87041a90ce4b657da91aecee2d0e0ef28d) and [dense unit-cost hardness at fixed cut target](https://github.com/eliottcassidy2000/math/commit/81599f02ad626f6d5a15e572b79ab4f64dc23212). In the weighted regime even a literal sunflower, with one private clock per required layer and all other clocks shared, can encode arbitrary set cover. Enforcing the *whole local matching polytope* on every layer still gives exactly the fractional set-cover value after subtracting the fixed offset.

## Pair the clocks of each set

Let there be m sets S_i with costs c_i>0 covering a t-element universe. Assume each element belongs to a set. Make a common core of 2m clocks u_i,v_i and one private clock x_j for each universe element. The required layers are exactly the sets C∪{x_j}, where C is that common core. Use cut target D=2m−1 and all report pairs in each layer. A kept bank is feasible precisely when the omitted edges form a matching in each layer: degree at least 2m−1 allows at most one omission at each vertex; conversely the smaller side of a cut of size r gives at least r(2m−r) retained crossing edges.

In the savings (omitted cost) objective, weight core pair u_i v_i by c_i, eligible private pair x_j u_i by W when j∈S_i, and every other pair by zero. Take W>max_i c_i. The best integer and local-polytope savings are respectively

    tW + Σ_i c_i − τ,
    tW + Σ_i c_i − τ_f,

where τ and τ_f are the integral and fractional weighted set-cover optima. Subtract from the total report weight if expressing the problem as kept cost. Thus the weighted bank is NP-hard by [Karp's set-cover reduction](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf), despite its simple layer shape. Distinct primes for the distinct petals realize this sunflower as actual squarefree-period prime layers. The proof does not give hardness at fixed D or bounded pair multiplicity.

## The integral and fractional reads are both exact

Remove all zero-weight omissions; this cannot hurt savings or violate a matching constraint. Let z_i be one minus the omission of u_i v_i, and let y_ji be the omission of x_j u_i. In an integral bank, z_i=1 opens set i: it makes u_i available independently in every eligible petal. For a chosen set of open pairs, best leaf savings are W times the number of covered elements, and core savings are Σ_i c_i(1−z_i). Opening another set to cover an uncovered element costs at most max c_i but earns at least W. Thus every optimum covers all and pays τ in core savings.

For the fractional statement impose the convex hull of all integral omission matchings on **each individual layer**, with common report variables identified across layers. After dropping the zero coordinates, the exact local projection on layer j is

    0≤z_i≤1,   0≤y_ji≤z_i for i eligible,   Σ_i y_ji≤1,

with ineligible y coordinates zero. The inequalities are necessary. To see sufficiency, choose the private omission x_j u_i with probability y_ji, and choose none with the remaining probability. On outcomes not using u_i privately, omit u_i v_i with probability (1−z_i)/(1−y_ji). These ratios lie in [0,1] (when y_ji=1 the core omission is zero). The disjoint core pairs can be sampled independently conditional on the chosen private omission. This realizes the claimed local marginals by actual matchings, not merely by degree-feasible vectors.

For fixed z, best fractional leaf savings are W Σ_j min(1,Σ_(i:j∈S_i) z_i). If a row has deficit d>0, increase eligible z's by total d, possible because that row is nonempty. This costs at most d max c_i and improves the leaf saving by at least Wd, with no adverse effect elsewhere. Hence at an optimum there is no deficit, leaving exactly the weighted fractional set-cover LP. Local blossom constraints cannot repair the discrepancy, because the distributions over whether a core pair is omitted do not in general combine into a single global realization.

For a three-set triangle instance (each element is in exactly two of the sets, unit set costs, W=4), the retained optimum is 14, while the full local-polytope relaxation gives 13.5. The gap is inherited from the half-cover, not an odd cycle within any one local matching polytope.

If strictly positive *integer* report costs are required for the hardness claim, scale all nonzero integer weights by an integer L exceeding the number of reports and replace every zero by 1. The savings divided by L and rounded down recover the unperturbed integer optimum: background savings are less than L. The exact fractional identity above is for the unperturbed weights.

## Finite replay

The exact integral comparison was checked for every ordered family of up to three nonempty eligibility rows on up to four sets, including unequal set costs.

```js
let tested=0;
for(let m=1;m<=4;m++)for(let t=1;t<=3;t++){
 const max=(1<<m)-1,c=Array.from({length:m},(_,i)=>i+1), W=m+1;
 const cost=S=>c.reduce((s,w,i)=>s+(S>>i&1)*w,0);
 function visit(A){
  if(A.length<t){for(let q=1;q<=max;q++)visit([...A,q]);return;}
  let cover=Infinity,saved=-Infinity;
  for(let open=0;open<=max;open++){
   const covered=A.filter(a=>a&open).length;
   if(covered===t)cover=Math.min(cover,cost(open));
   saved=Math.max(saved,cost(max^open)+W*covered);
  }
  if(saved!==W*t+cost(max)-cover)throw Error("cover identity");
  tested++;
 }
 visit([]);
}
console.log({tested});
```
