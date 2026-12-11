# A tetrahedron ring separates all within-parity mixture contrasts

**PROVED.** In the [four-row even factor ring](heraclitus_cyclic_factor_join_parity_optimal_quadratic_reads_20261211.md)
on 2m variables, take two distinct normalized linear factors on
each cyclic edge. Assume the factors on any one edge differ in
the coefficient at *each* of its two endpoints. For arbitrary
mixtures of valid row tuples, the full row-sum polynomial
recovers exactly the two probability marginals on the parity
registers, with no information about their coupling.

The affine mixture dimension that first appears at coefficient
degree k is exactly

    2 binom(m,k)   for even k≥2,
    0              for odd k or k=0,1.

Thus the full mixture polytope is affinely a product of two
simplices of dimension 2^(m−1)−1, not the simplex on all pure
gluings. Example: with twelve variables and six edges per parity,
the newly visible dimensions are 30,30,2 at degrees 2,4,6.
This goes beyond deciding one gluing from generic quadratic
probes; the degree filtration here works under the stated
endpoint nondegeneracy, without generic extra weights.

## Separate the two marginals despite their shared variables

Number the vertices cyclically x_0,…,x_(2m−1). Let
E_i join x_(2i),x_(2i+1), and O_i join x_(2i+1),x_(2i+2),
indices modulo 2m. By the known even-ring color classification,
one pair of rows uses all the E edges and the other pair uses
all the O edges. The two factors on each edge can be assigned
to its two rows by a sign, modulo a common flip within that parity.
Each pair of sign assignments is a valid unordered tuple.
On a single edge put S equal to the sum of its two factors
and D equal to their difference. For each parity separately,
the sum of its two rows is

    2^(1−m) sum_(J even) ε_J ∏_(i∈J) D_i ∏_(i∉J) S_i.

This is the [binary mixture expansion](kaczynski_positive_block_gluing_simplex_p_option_rank_20261211.md)
within a parity. The subtlety is that the even and odd register
polynomials use the *same* variables in different partitions.
Their sum immediately discards the coupling of the two sign
assignments, but it is not immediate that it keeps both marginals.

For a raw degree-k squarefree monomial and a fixed parity,
if any two of its variables touch the same edge, that entire
parity's contribution vanishes: a row has just one linear factor
on the edge. Otherwise those variables touch a k-set of edges.
After the already known lower-order terms are subtracted, when
k is even the remaining term for this parity is one
k-interaction, with coefficient proportional to the product
of the k endpoint coefficients from D. It is nonzero by
assumption. When k is odd no new term can occur. Monomials
of degree k or less cannot see larger even interactions.

## Force a collision at progressively smaller cyclic gaps

For k≥2 even, proceed by induction on the smallest forward
cyclic gap between consecutive indices of the target k-set
in its parity register. For E_i and E_(i+g) at that minimum
gap, choose their two endpoints toward one another:
x_(2i+1) and x_(2(i+g)). The other parity sees O_i and
O_(i+g−1). Choose either endpoint on each remaining target edge.

- If the other parity has a repeated edge, its entire contribution
  vanishes. This always happens at gap one.
- Otherwise it now has a k-set of edges with minimum gap at most
  g−1. Its k-interaction is already recovered.

Apply the same argument from O to E: O_i and O_(i+g)
use the inner endpoints on E_(i+1) and E_(i+g).
Induct simultaneously for the two parities. Read degrees in
increasing order, and within a degree read gaps in increasing
order. This recovers both k-interactions separately even though
every given variable belongs to both partitions. It proves the
rank ledger and, after all degrees, the full two marginal laws:
the even Walsh products form the Fourier basis on sign words
modulo global reversal. Arbitrary pairs of marginal laws occur
by taking their product measure. For example correlating one
fair sign comparison across the two parities, or making those
two comparisons independent, gives the same full sum whenever
both marginals agree.

## Archive connection and checks

[S151](../../00-navigation/S151.md) distinguishes local
incidence colors from scalar metagraph readings; closing the
two edge partitions here creates an invisible *coupling* rather
than an invisible component polynomial. The
[join-tree carry note](ramanujan_triangle_tetrahedron_factor_join_carry_20261211.md)
uses separators for one gluing, and the cyclic note gives the
two parity registers. The new step is the shrinking-gap
collision, which separates mixtures without requiring disjoint
variable sets. The older [Stanley chromatic-function
source](https://math.mit.edu/~rstan/pubs/pubfiles/100.pdf#page=2)
separates the full weighted coloring inventory from its principal
specialization to a count; the factor-ring proof likewise
retains a filtration of labeled contrasts instead of treating
fiber size as the dimension of its observed mixtures. This is
not a claim about arbitrary factor hypergraphs or the
unrestricted integer sum–product problem.

Replay: 12 degree layers, 5,954 monomial rows, 240 independent
top-grade contrasts over F_101 using nonzero endpoint differences.
The proof works over the reals with any nonzero endpoint
differences; the finite ranks are checks.

```js
const pop=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
const mod=x=>(x%101+101)%101;
function rank(A,d){
 let k=0;for(let j=0;j<d;j++){
  const i=A.findIndex((z,h)=>h>=k&&z[j]);if(i<0)continue;
  [A[i],A[k]]=[A[k],A[i]];
  let inv=1;while(mod(inv*A[k][j])!==1)inv++;
  A[k]=A[k].map(v=>mod(v*inv));
  for(let i=k+1;i<A.length;i++){const b=A[i][j];if(b)A[i]=A[i].map((v,l)=>mod(v-b*A[k][l]));}
  k++;
 }return k;
}
let layers=0,raw=0,contrast=0;
for(let m=2;m<=7;m++)for(let k=2;k<=m;k+=2){
 let ids=new Map();for(let q=0;q<2;q++)for(let j=1;j<2**m;j++)if(pop(j)===k)ids.set([q,j].join(","),ids.size);
 const addresses=x=>[Math.floor(x/2),(Math.floor(x/2)-1+x%2+m)%m], A=[];
 for(let w=1;w<2**(2*m);w++)if(pop(w)===k){
  const row=Array(ids.size).fill(0);
  for(let q=0;q<2;q++){
   let s=0,W=1;
   for(let x=0;x<2*m;x++)if(w>>x&1){
    const b=1<<addresses(x)[q];if(s&b){W=0;break;}
    s|=b;W=mod(W*(1+(3*x+2*q)%7));
   }
   if(W)row[ids.get([q,s].join(","))]=W;
  }
  A.push(row);raw++;
 }
 if(rank(A,ids.size)!==ids.size)throw Error([m,k]);
 layers++;contrast+=ids.size;
}
console.log({layers,raw,contrast});
```
