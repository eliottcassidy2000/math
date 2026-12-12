# An optimal sparse weighted repair of a dyadic Boolean interval gap

[Fermat's rigidity](https://github.com/eliottcassidy2000/math/commit/98f3ca08bae796af82411f94cd382226cf55cbb8) and [Lagrange's one-sample test](https://github.com/eliottcassidy2000/math/commit/a935044e6e054c6f734a4053348374f83168e99b) show that a nonconvex Boolean inclusion tile cannot be an additive flow mod p² on its existing comparable support. If newly retained entries must all be canonical, a missing d-face requires its entire interval, all 2^d addresses. Change the question: the old two endpoints remain marked and must still read t^d mod p, but new comparable entries may be individually weighted (including zero). How many actual intermediate addresses are necessary?

**Sharp dyadic answer.** For a two-endpoint gap of distance 2^a, a≥0, exactly **a hidden addresses** are necessary and sufficient for a formal additive flow over Z/4 in this graded comparable-support model. The flow can keep the original endpoint coefficient exactly one mod 4, not merely odd.

## What is allowed

Adjoin addresses from the Boolean interval between the marked endpoints. A polynomial matrix F(t) has identity diagonal and, for strict comparable U⊂V, an entry w_(V,U)t^(|V−U|) of any chosen coefficient mod 4; all other entries are zero. Require F(s+t)=F(s)F(t) as a formal polynomial identity. The observed endpoint entry is of degree 2^a with an odd coefficient. This is not a deformation of the full canonical tile: coefficients involving new states may be different mod 2.

## Lower bound, and its extension to every prime

Write F(t)=Σ A_j t^j. In every additive flow coefficient comparison gives A_i A_j=binom(i+j,i)A_(i+j). At distance d=2^a the central binomial coefficient binom(d,d/2) is 2 times a unit. Thus the marked endpoint of A_(d/2)^2 is nonzero mod 4 and divisible by 2. At least one genuine path via a retained midpoint contributes a product not divisible by 4. On that path at least one of its two d/2 edges has odd coefficient. Repeat on that edge. Each stage uses a new nested midpoint and the depth is a, forcing at least a hidden states.

The same argument at any prime p with d=p^a gives a lower bound N_a on the number of intermediate states:
```
N_0=0,     N_a ≥ (p−1)+(p−1)N_(a−1).
```
Indeed A_(p^(a−1))^p = [(p^a)!/(p^(a−1)!)^p] A_(p^a), and its scalar has p-valuation exactly one by the factorial valuation formula. One contributing length-p path is nonzero mod p², and at least p−1 of its edges have unit coefficient. The p−1 midpoint states are distinct, and those p−1 unit-edge open intervals are disjoint. This proves the bound. No optimal construction for odd p is asserted.

## Upper bound over Z/4: keep just the dyadic rank chain

Choose a single nested chain at relative ranks 0,1,2,4,...,2^a. On this chain put
```
F(t)_(j,i) = binom(j,i) t^(j−i)    for retained i≤j .
```
On the full rank chain with all ranks this is just the translation action on polynomials, or follows by the exact identity binom(j,i)binom(j−i,u−i)=binom(j,u)binom(u,i). Now omit all ranks except the dyadic ones. For j=2^b and any omitted u<j, the valuation v₂ binom(2^b,u)=b−v₂(u) is at least two, because the unique middle index with valuation one is j/2 and it is retained. Therefore every omitted intermediate contribution already vanishes mod 4. The restricted chain remains an actual flow, has a hidden states, and has binom(2^a,0)=1 at the marked corner.

For instance, distance eight uses the five ranks 0,1,2,4,8 rather than 256 Boolean addresses. The even weights on successive dyadic arrows absorb the first binomial carry; all off-origin arrows skipping a rank vanish mod 4. The marked endpoint still reads t^8. This separates the cost of canonical support completion from the cost of adding weighted intermediate states. It does not give an integral lift or a global arithmetic descent theorem.

Replay checks 14,637 exact coefficient identities through distance 512.

```js
function binomRow(n){const a=[1n];for(let i=1;i<=n;i++)a[i]=a[i-1]*BigInt(n+1-i)/BigInt(i);return a;}
let terms=0,kept=0;
for(let a=0;a<=9;a++){
 const d=2**a,R=[0,...Array.from({length:a+1},(_,i)=>2**i)],S=new Set(R);
 const rows=new Map(R.map(j=>[j,binomRow(j)]));
 for(const j of R)for(const i of R)if(i<j){
   const r2=binomRow(j-i),bj=rows.get(j);
   for(let u=i;u<=j;u++){
    const lhs=bj[i]*r2[u-i]%4n;
    const rhs=S.has(u)?bj[u]*rows.get(u)[i]%4n:0n;
    if(lhs!==rhs)throw Error([a,i,u,j]);terms++;kept+=+S.has(u);
   }
 }
}
return {terms,kept};
```
