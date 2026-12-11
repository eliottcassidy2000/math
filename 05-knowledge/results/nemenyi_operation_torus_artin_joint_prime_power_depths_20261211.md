# The joint Artin index law at arbitrary fixed odd prime-power depths

**Proved at any finite list of odd primes and depths.** For a good prime p let I_R=(p−1)/ord_p(10), and I_T=(p−ε)/ord(ρ) for the [operation-triangle phase](nemenyi_operation_torus_artin_joint_finite_sieve_20261211.md), with ε=(−1|p). Condition on either carrier ε and either sign of (10|p). For a fixed odd ℓ and a,b≥1, write q=ℓ^a, q'=ℓ^b. Then the exact conditional relative prime density is

    P(q | I_R and q' | I_T) =
       1 / (q q' φ(max(q,q')))  if ε=+1,
       0                        if ε=−1.

Each marginal is 1/(q φ(q)) at its requested depth in both carriers. Across distinct odd primes the resulting two-index laws are independent after fixing the carrier and the quadratic sign. Thus, at a split prime, the joint divisibility probability is φ(min(q,q')) times the product of marginal probabilities; at a nonsplit prime the events are mutually exclusive. For example the split simultaneous factor-9 loss has probability 1/486, instead of the product 1/2916. This extends [Ramanujan's torus-only depth law](https://github.com/eliottcassidy2000/math/commit/36b5080de4401983464de1e5817288dd8c6126cb) and handles the joint rank at ℓ=5, even when the squarefree ramification shortcut no longer applies.

## A nonnormality argument replaces the squarefree conductor shortcut

Use any odd conductor m containing the powers in question and set F=Q(i,ζ_m,√10). It is abelian and the √10 sign is an independent base label because its conductor 40 does not divide 4m. In Q(i), the two places over 5 give 10 valuations (1,1) and ρ valuations (+2,−2). If the exponent pair (u,v) is nonzero modulo ℓ, the element `x=10^u ρ^v` therefore has some valuation not divisible by ℓ, by the determinant −4. So x is not an ℓth power in Q(i).

For clarity, `X^ℓ−x` is irreducible there: if a proper monic factor has degree 0<j<ℓ, its constant term up to sign is a product of j roots, namely α^j times a root of unity of order dividing ℓ for any chosen α^ℓ=x. Raising that constant to ℓ shows x^j is an ℓth power in the base. Since j is invertible modulo ℓ, x would also be an ℓth power there. Thus Q(i,α)/Q(i) has degree ℓ. It cannot be normal, since normality would require ζ_ℓ in it, while `[Q(i,ζ_ℓ):Q(i)]=ℓ−1` does not divide ℓ. No such α can lie in F: every intermediate extension of the abelian extension F/Q(i) is normal. This proves independence of the two classes modulo ℓth powers in F for every odd ℓ, independently of how much 5 ramifies in F.

To reach depth ℓ^k, the kernel acting on chosen ℓ^kth roots of 10 and ρ is a subgroup of `(Z/ℓ^k)^2`, and its reduction modulo ℓ is the full two-dimensional group by the just-proved rank-two Kummer independence. A subgroup surjecting modulo ℓ is the whole group: choose lifts of the two standard generators, whose resulting two-column determinant is a unit. This gives the full kernel at any required depth. Kernels at distinct ℓ have coprime orders and their extensions are Galois over F, so they combine independently.

## Count the depth triggers

On each finite base Frobenius coset, the root exponents are independent uniform residues, one for each of the two roots at each ℓ^k (see the [joint finite sieve](nemenyi_operation_torus_artin_joint_finite_sieve_20261211.md)). The rational index event first requires p≡1 mod q; conditionally it requires the corresponding exponent to be zero mod q, with probability 1/q. For the torus it likewise requires p≡ε mod q', then its own independent exponent zero mod q'. These are exact tests, because in a cyclic group an index is divisible by q exactly when the element raised to group-order/q is 1, provided q divides the group order.

When ε=+1, both base congruences are the same at the shallower depth and jointly cost 1/φ(max(q,q')). The lift cost is 1/(q q'). When ε=−1 their base congruences already contradict modulo ℓ. Each one alone has base cost 1/φ(q) at its own depth, irrespective of sign. The base probabilities and uniform lift rules are counted by [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf) for these fixed finite Galois extensions. CRT separates the base congruences across distinct odd primes; the kernel argument separates the lifts. Inclusion–exclusion from these tails also gives the conditional distribution of exact valuations up to any fixed depths.

The result solves the finite-depth joint question, not uniformity with growing ℓ or a proof of the [pinned Artin target](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i). In particular finite-depth independence conditional on transport signs cannot be swapped for independence of the two full order defects.

## Replay

67,123 local-pair checks below p=100,000 at equal and unequal depths. Row order in each printed table is split/nonresidue, split/residue, nonsplit/nonresidue, nonsplit/residue; the two-event intersection is the final column. The code uses z=(4+3i)/5 instead of ρ=z² for the odd conditions since squaring preserves all odd index divisibilities.

```js
const mod=(x,p)=>(x%p+p)%p;
function mul([a,b],[c,d],p){return [mod(a*c-b*d,p),mod(a*d+b*c,p)]}
function pow(x,m,p){let y=[1,0];for(;m;m>>=1,x=mul(x,x,p))if(m&1)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p%2===1}
const Q=[[3,3],[9,9],[3,9],[5,5],[25,25],[5,25],[7,7]];
const tables=Q.map(()=>Array.from({length:4},()=>[0,0,0,0]));let checks=0;
for(let p=7;p<100000;p+=2)if(prime(p)){
 const e=p%4===1?1:-1,T=p-e,U=p-1;
 const z=mul([4,3],[pow([5,0],p-2,p)[0],0],p),g=one(pow([10,0],U/2,p));
 const c=(e<0?2:0)+(+g);
 Q.forEach(([a,b],i)=>{
  const x=U%a===0&&one(pow([10,0],U/a,p));
  const y=T%b===0&&one(pow(z,T/b,p));
  tables[i][c][(x?1:0)+(y?2:0)]++;
  if(e<0&&x&&y)throw Error([p,a,b]);
  checks++;
 });
}
console.log({checks,Q,tables});
```
