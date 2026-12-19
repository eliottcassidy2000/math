# Four marginal phase resets can require longer than the polynomial degree bound

Continue [Erdős's two-modulus phase reset](https://github.com/eliottcassidy2000/math/blob/d38ddf078e712a9a4269397212f9c75a86b8bec7/research/marked-tower-two-modulus-optimal-phase-reset.md). On each fractional phase fiber a nonnegative weight polynomial must vanish at all nontrivial roots for each requested residue modulus. Write [n]=1+x+⋯+x^(n−1), and let L be the monic polynomial lcm of the requested [n]'s. The shortest contiguous allowed support span in phase units is one more than the minimum degree of a nonzero nonnegative-coefficient multiple of L: the lower bound is fiberwise, and for the upper bound use the same coefficient vector on each unit band. Equivalently for the labeled tower this is the hit-weighted log-size span, prior to converting phase length back to size.

**Three moduli always attain the bare degree bound. Four can fail.** For the two four-modulus examples below, the optimal spans are respectively 187 and 683, rather than deg L+1=186 and 680.

## Three moduli

For a,b,c, put d_ab=gcd(a,b) and d_abc=gcd(a,b,c), with analogous pair notation. By the [cyclotomic divisor description of q-integer lcms](https://link.springer.com/article/10.1007/s40993-021-00242-4),

    L = [d_abc] · ([a]/[d_ab]) · ([b]/[d_bc]) · ([c]/[d_ac]).

Each ratio has nonnegative coefficients because its denominator index divides its numerator index. This applies also if some moduli coincide or divide one another.

## Four moduli: two positivity obstructions

Use the squarefree graph incidence recipe: put different primes on the edges of a four-vertex graph and give each vertex the product of incident primes. Pair gcds are the shared edge primes and triple gcds are one. Hence L is the product of the four vertex q-integers divided by the product of all edge q-integers. Every coefficient calculation below is reproduced by monic integer long division.

* For the 5-edge graph with moduli (21,55,66,70), L has degree 185 and begins 1−x+x². It fails nonnegativity, but (1+x)L is nonnegative. This adds exactly one degree.
* For the complete graph with moduli (110,182,195,231), L has degree 679 and begins 1−2x+2x². Suppose degree at most two could be added to make LQ nonnegative. The reciprocal of L is L, so averaging LQ with its reciprocal yields another nonzero nonnegative multiple with symmetric quotient. For degree one the symmetric quotient is proportional to 1+x and fails at x. For degree two it is proportional to 1+ax+x², and the first two nonconstant coefficients require a≥2 and a≤3/2, impossible. Degree zero already fails. On the other hand (1+x)(1+x+x²)L is nonnegative, adding exactly three degrees. To justify the symmetrization for a minimal solution, first trim any vanishing constant term by shifting down (L has constant one); then both end coefficients are positive and the symmetric quotient can be normalized at the ends.

Thus four separate residue marginals may already force a genuine positivity correction. This is a finite phase-weighting result for the labeled sampling model, not about arbitrary automorphism towers.


## In fact four moduli can have any prescribed positive overhead

Let G be K₄ with one edge removed (five edges). Take **pairwise coprime** edge labels n_e≥2, not necessarily prime, and let p be their minimum. As before the four vertex moduli are products of incident labels and the lcm is the product of four vertex q-integers divided by the five edge q-integers. Below degree p this is simply 1−x: for all indices n≥p, [n] agrees with 1/(1−x) modulo x^p. If a multiplier Q has degree d<p−1, the coefficients of LQ through degree d+1 include the entire polynomial (1−x)Q. They cannot all be nonnegative, since that nonzero polynomial vanishes at 1. Thus the positivity overhead is at least p−1.

Conversely multiply by [p], which removes the denominator from an edge of smallest label. Assign the four remaining edges to distinct incident vertices. Such an assignment exists by Hall's condition: any subset of i edges in a simple graph on four vertices meets at least i vertices for i≤4 (at most three edges can lie on three vertices). Divide each vertex q-integer by the label of its assigned edge; all four ratios are nonnegative geometric polynomials. Their product is [p]L. The overhead is therefore **exactly p−1**. Given any desired overhead d≥1, take the minimum label p=d+1 and take four distinct primes larger than p for the other edges.

The number of moduli (four) is minimal by the three-modulus identity above, but the added support length is unbounded within that fixed number. This uses only overlap in the pairwise gcds and the nonnegativity of weights, not joint reset constraints.

## Exact replay

```js
const G=n=>Array(n).fill(1n), mul=(a,b)=>{
 const c=Array(a.length+b.length-1).fill(0n);
 for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];
 return c;
};
function div(a,b){
 a=a.slice();const q=Array(a.length-b.length+1).fill(0n);
 for(let i=q.length-1;i>=0;i--){q[i]=a[i+b.length-1];for(let j=0;j<b.length;j++)a[i+j]-=q[i]*b[j];}
 if(a.some(Boolean))throw Error("division");return q;
}
for(const [mods,edges,d,first,fix] of [
 [[21,55,66,70],[2,3,5,7,11],185,-1n,[1n,1n]],
 [[110,182,195,231],[2,3,5,7,11,13],679,-2n,[1n,2n,2n,1n]]
]){
 const L=div(mods.map(G).reduce(mul),edges.map(G).reduce(mul));
 if(L.length!==d+1||L[1]!==first||L[2]!==-first||mul(L,fix).some(x=>x<0n))
  throw Error("phase positivity certificate");
}
```
