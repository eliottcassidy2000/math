# Two error balls: the exact separator degree is a Pascal carry test

This isolates the two-shape problem from [the quartic cap-14 decoder](https://github.com/eliottcassidy2000/math/blob/e7cec8d9538b7a35f70be660410a063a4b8c2571/research/gilbreath_cap14_blind_wrong_bit_quartic_optimum_20261214.md) and the [three disjoint parity rails](https://github.com/eliottcassidy2000/abstract-structures/blob/3094028a92b6a7ff60e6d0c83027ccad602211be/abstract-concepts/gilbreath-unflagged-bit-error-degree-four-versus-seven-taps.md).

**Theorem.** Two Boolean words are at Hamming distance d. Require a polynomial on the raw Boolean bits to be exactly 0 on the first word's radius-a ball and exactly 1 on the second word's radius-b ball. If d≤a+b, this is impossible. If d>a+b, the minimum total degree over a field of characteristic p>0 is

```
a + 1 + max { j : 0 ≤ j ≤ b, adding a+j has no base-p carry }.
```

Over characteristic zero the degree is a+b+1. Additional differing bits beyond a+b+1 cannot lower this minimum, even for asymmetric polynomials. In characteristic two with equal radii t the degree is the smallest power of two strictly greater than t. The majority degree at distance 2t+1 is the usual one (see the majority example in [*Fast Algebraic Attacks and Decomposition of Symmetric Boolean Functions*](https://arxiv.org/abs/0910.4632)); the point here is the bound for partial specifications at **every** larger distance and for unequal radii. For example, binary radii (1,2) need degree 4, but (2,2) also need degree 4. Over characteristic 3 even (1,1) needs degree 3.

## Lower bound without symmetrizing

If d≤a+b, walk on a shortest path between the centers to a point in both balls. Otherwise freeze common coordinates, complement the necessary bits and work with centers 0^d and 1^d. These operations preserve or reduce degree. Reduce all monomials to squarefree ones without raising degree.

Write f(x)=Σ_S c_S x^S. Vanishing on the first ball implies c_S=0 for |S|≤a by evaluating on subsets in increasing size. In coordinates y_i=1−x_i, f(1−y)−1 vanishes on the second local ball, so all its coefficients up to degree b are zero. Put P(z)=Σ_S c_S z^|S|. Equivalently evaluate the multilinear polynomial at all coordinates formally equal; this is **not** Boolean degree symmetrization or a population-count substitution on Boolean input. The two conclusions yield
```
P(z) = 0 mod z^(a+1),
P(z) = 1 mod (z−1)^(b+1).
```
The residues determine a unique representative of degree at most a+b+1. It is
```
P0(z) = z^(a+1) Σ_{j=0}^b (−1)^j binom(a+j,a) (z−1)^j.
```
The sum is the truncated expansion of z^(−a−1) at z=1. The degree of P0 is a+1 plus the last j≤b with binom(a+j,a) nonzero in the field; the expansion of (1+X) in base-p digit blocks gives the no-carry test. This proves the bound, even though aggregating coefficients by degree could have lost other multivariate constraints.

## Matching decoder

Pick any a+b+1 coordinates on which the two centers differ and orient them so the first center is all zero. The threshold at weight a+1 on just those coordinates is correct on both balls. For any subset of size k its coefficient in the multilinear expansion is zero for k≤a; otherwise it is
```
Σ_{i=a+1}^k (−1)^(k−i) binom(k,i) = (−1)^(k−a−1) binom(k−1,a).
```
This follows from subset inversion and Pascal cancellation. With k=a+1+j, the last nonzero coefficient occurs exactly at the predicted degree. For a=b=t and p=2, put h=2^floor(log2 t) when t>0; the largest eligible j is the bitwise complement of t in the bits below 2h, namely 2h−1−t, which is strictly below h and hence ≤t. This gives 2h. For t=0 the degree is 1.

Disjoint affine parity rails also compose with this threshold: if all rails agree on the uncorrupted label and a raw bit can flip at most one rail, then a+b+1 rails provide this degree upper bound. The two-ball bound is sharp for independent raw rails, not necessarily for restricted corruption images or a common decoder across many pairs.

## What this explains in the capped strip

For any one radius-one shape collision with disjoint balls, degree two is always enough over F2. The quartic at six taps therefore measures **compatibility across pairs**, not an unusually expensive pair. Re-encoding by three disjoint parity rails with one extra tap replaces those shared constraints by one common pair of rail centers, making the quadratic possible. The same diagnostic applies to noisy tournament observations only after identifying the two candidate bit patterns and certifying the error model. It says nothing about the number of Hamilton paths or the prime-2 wall.

Three archive moves changed the test: [monomial lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-marks-and-monomial-lifts.md) separated pair constraints from gluing; [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) suggested keeping the two local jets; [Catalan popcount](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-tree-popcount-exact-degree-barrier.md) suggested testing the carry in the final coefficient. These are transfers of proof moves, not equivalences of the underlying problems.

## Exact cross-check

This checks the full multilinear column space through dimension seven, all disjoint-ball radii and four characteristics (336 instances), without using the one-variable reduction for the solver:

```js
function check() {
  const wt=x=>x?1+wt(x&(x-1)):0;let checks=0;
  for(const p of [2,3,5,7])for(let n=1;n<=7;n++)for(let a=0;a<n;a++)for(let b=0;b<n-a;b++){
   const nocarry=(u,v)=>{while(u||v){if(u%p+v%p>=p)return false;u=Math.floor(u/p);v=Math.floor(v/p);}return true;};
   let want=a+1;for(let j=0;j<=b;j++)if(nocarry(a,j))want=a+1+j;
   const S=Array.from({length:1<<n},(_,i)=>i);
   const X=S.filter(x=>wt(x)<=a||wt(x)>=n-b);
   const B=[],inv=Array.from({length:p},(_,i)=>Array.from({length:p},(_,j)=>j).find(j=>i*j%p===1));
   function reduce(v){
     for(let i=0;i<v.length;i++)if(v[i]){
       if(!B[i])return i;
       const c=v[i];for(let j=i;j<v.length;j++)v[j]=(v[j]+(p-c)*B[i][j])%p;
     }
     return -1;
   }
   let got=-1;
   for(let d=0;d<=n;d++){
    for(const s of S)if(wt(s)===d){
     const v=X.map(x=>+( (x&s)===s)),i=reduce(v);
     if(i>=0){const c=inv[v[i]];B[i]=v.map(k=>c*k%p);}
    }
    if(reduce(X.map(x=>+(wt(x)>=n-b)))<0){got=d;break;}
   }
   if(got!==want)throw Error([p,n,a,b,got,want]);
   checks++;
  }
  return checks;
}
if(check()!==336)throw Error("fixture count");
```
