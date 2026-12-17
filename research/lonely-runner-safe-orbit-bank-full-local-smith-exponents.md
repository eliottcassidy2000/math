# Every Smith exponent of the complementary orbit bank

The [orbit compression](https://github.com/eliottcassidy2000/math/blob/7c51827e3b5cd1aae3a571d5c327bef60b5aff96/research/littlewood-lonely-runner-joined-orbit-complement-rank-one-smith.md) reduces the safe mask to M=diag(a_i)−1 b^T, with gcd(a_i,b_i)=1 for all i. It gives modular nullity and the determinant. Here is the exact local Smith list, including all powers of every prime.

Let there be n≥2 orbits. If the raw diagonal matrix has ordered invariant factors d_1|...|d_n, the complementary matrix has invariant factors

    1, d_1, d_2, ..., d_(n−2),
    |det M|/(d_1 ... d_(n−2)).

A zero determinant places a zero in the last slot, and the other fixed free orbit directions from the original compression are unchanged. For n=1 the matrix is simply [a_1−b_1].

Equivalently at an auxiliary prime p sort α_1≤...≤α_n, with α_i the valuations of the a_i. Write H=1−Σ b_i/a_i. For H≠0 put e=v_p(H)+α_n≥0. The safe bank has valuations

    0, α_1,...,α_(n−2), α_(n−1)+e.

The **combined** bad-and-safe bank instead retains α_1,...,α_(n−1), with no e shift, as in the prior result. Thus the safe and the combined banks have the same smaller factors. The sole possible new deficit from keeping only the safe side is an inflation of the last survivor.

## Determinantal-divisor proof

For 1≤r<n, let Δ_r be the gcd of all r-minors. The exact identity is

    Δ_r(M) = Δ_(r−1)(diag(a_i)).

In a minor, a determinant expansion can use at most one column of the rank-one term: two such columns are proportional. Every nonzero term therefore contains a product of at least r−1 distinct selected diagonal entries. This proves the indicated divisibility.

For a prime p dividing at least one a_i, choose a set I of r−1 indices of smallest valuations, avoiding one index j of largest valuation. This is always possible, including ties, since r<n. Choose i outside I union {j}. The minor with row indices I union {i} and column indices I union {j} is, up to sign, exactly

    b_j product_(k in I) a_k.

To see this, the row i can only be supplied by the common rank-one direction, and the column j has no diagonal in the selected row set; the other r−1 entries can be taken on their diagonal only. Since b_j is a unit at p, this minor attains the lower valuation precisely. If no a_i is divisible by p, the diagonal is invertible modulo p and a rank-one perturbation has rank at least n−1 there, so every Δ_r with r<n is a p-unit. This proves equality at all primes, including those absent from the original raw defects. Finally the determinant lemma gives det M=(product_i a_i)H.

## Where exponent inflation can occur

If the largest positive α_n occurs at a unique index j, then a_j H is a unit at p: in a_j−Σ b_i a_j/a_i, only the j-th summand stays nonzero modulo p. Thus a unique maximal raw defect at p disappears on the safe side just as on the combined side. If maxima tie, put a_i=p^(α_i)u_i with p-unit u_i. For α_n>0, a positive e occurs exactly when Σ_(i:α_i=α_n) b_i/u_i≡0 modulo p. Further cancellations in that same rational sum govern the higher digits. If p does not divide any a_i, a new p-primary factor can enter only in the final slot, and its valuation is precisely v_p(H).

For the physical 323-column example the safe factor is 1932=2²·3·7·23, the combined factor is 6, and their common lower list has no nonunits. In a larger example a test of mod-p nullity alone cannot tell whether the final surviving factor has inflated. The exact minor identity identifies *which* factor can change, not just its determinant contribution.

## Independent small replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const choose=(n,k,s=0)=>k===0?[[]]:Array.from({length:Math.max(0,n-s-k+1)},(_,i)=>i+s).flatMap(i=>choose(n,k-1,i+1).map(r=>[i,...r]));
function det(A){return !A.length?1:A[0].reduce((z,x,i)=>z+(-1)**i*x*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0);}
const cases=[[[1,3,3,2,2,1,1,1,1],[1,4,4,3,3,12,12,12,12]]];
let seed=9721;function rng(m){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return seed%m;}
for(let t=0;t<150;t++){
 const a=[],b=[],n=2+rng(4);
 for(let i=0;i<n;i++){let x=1+rng(14),y=x+rng(18);while(gcd(x,y)!==1)y++;a.push(x);b.push(y);}
 cases.push([a,b]);
}
for(const [a,b] of cases){
 const n=a.length,M=a.map((x,i)=>b.map((y,j)=>(i===j?x:0)-y));
 // All minors for small synthetic matrices; compressed determinant for the actual nine-orbit board.
 if(n<=5)for(let r=1;r<n;r++){
   let actual=0,expected=0;
   for(const I of choose(n,r))for(const J of choose(n,r))actual=gcd(actual,det(I.map(i=>J.map(j=>M[i][j]))));
   for(const I of choose(n,r-1))expected=gcd(expected,I.reduce((v,j)=>v*a[j],1));
   if(actual!==expected)throw Error([a,b,r,actual,expected]);
 }
 const target=a.reduce((x,y)=>x*y,1)-a.reduce((z,_,i)=>z+b[i]*a.reduce((x,y,j)=>i===j?x:x*y,1),0);
 if(n<=5&&det(M)!==target)throw Error("determinant lemma");
 if(n===9&&target!==-1932)throw Error("physical example");
}
```

This applies to the consecutive-power orbit presentation with coprime length parameters. It does not assume that arbitrary joined masks are rank-one updates and does not solve a Lonely Runner prime gate.
