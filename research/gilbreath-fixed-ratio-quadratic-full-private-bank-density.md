# A fixed ratio puts an indispensable full arm on nearly half the wheel

The [quadratic private-hole construction](https://github.com/eliottcassidy2000/math/blob/b163d3cf4367fafbef31d726fddb3ebcb70063f9/research/gilbreath-quadratic-wheel-private-hole-large-obstruction.md) can be made to lose exactly one arm to the stem, at one fixed positive ratio and on two different square-class lanes.

**Result.** Use C:K=481:166 and the width-eight alternating/full stem on letters 1,5. A set of primes of natural density **1/256** admits a fully explicit minimal obstruction of **(p−3)/2** full continuations. The marks live in a single quadratic coset; each has one named private hole. Depending on the lane this hole is at five or seven times the mark. For example, there are **22** indispensable branches on p=47, **610** on p=1223, and **803** on p=1609. This proves an exact size of the displayed minimal family, not the maximum size over all families. It is a synthetic wheel construction.

## Keep the first block in the same coset as seven middle addresses

Work first in coordinates C=481,K=166, centered at the endpoint of the common stem. The absolute middle gap is F=1311, so its nonzero offsets are −jF for j=1,…,8. The eight earlier positions outside the middle block have absolute values
```
15000, 14353, 13872, 13225, 12744, 12097, 11616, 10969.
```
Let χ be the quadratic character modulo p. Impose χ(2)=χ(3)=1 and exactly one of χ(5),χ(7) negative. Write j_*∈{5,7} for that single nonsquare multiplier in {1,…,8}. Additionally require
```
χ(19·23)=χ(31·463)=χ(59)=χ(12097)=χ(7·1567)=1.
```
Then F and all eight displayed numbers are nonzero squares: their squarefree parts, in order beginning with F, are 3·19·23, 2·3, 31·463, 3, 1, 2·3·59, 12097, 2·3, 7·1567. Thus the actual negative offsets from both blocks all lie in the coset of −F, except for the single middle position −j_*F. No condition on χ(−1) is needed; the chosen coset itself absorbs that sign. These conditions give independent sign equations: the four coordinates 2,3,5,7 and the five displayed products are linearly independent in rational square classes, as each of the five has a unique prime outside the preceding four. Quadratic reciprocity and the prime number theorem in progressions (equivalently Chebotarev for the compositum of the nine quadratic fields) give both lanes density 1/512 each. The [eighth-power wheel density calculation](https://github.com/eliottcassidy2000/math/blob/22de1d9f53b7ddbd97f7c57f4e44d0be12a4994a/research/gilbreath-wheel-character-test-exact-chebotarev-pass-density.md) uses an analogous count for a different observable, the size of a *minimum* cover rather than a large indispensable family.

## One exact private hole per mark

Choose all nonzero mark residues in the coset of −F except a=−F itself. For each chosen a, the eight offsets ja have seven points in that coset and one in the other coset, namely j_*a. It is visited by no other chosen branch and was not in the stem, because the only stem offset in that coset is −j_*F. Conversely the opposite coset is completely covered by these private positions plus that one stem point. Every residue in the main coset had seven possible source marks before deleting −F; at least six remain. Zero is already in the stem. Hence all branches together fill the prime, and removal of any one leaves its named private hole.

The physical base can use C=962,K=332, positive even and congruent units mod 3, with C<3K. For a chosen p in the class, K is a unit there (the only possible odd divisor 83 has χ(2)≠1). Pick each positive third letter on the full rail mod 3 and at its prescribed mark mod p, and lift high enough for the strict second hit. The physical factor two is a unit square on the qualifying primes. Finally apply the [usual wheel isolation](https://github.com/eliottcassidy2000/math/blob/11dfe4b6aeced8ea35a555aa57e083c61494f49a/research/gilbreath-width8-shared-prefix-four-way-and-unbounded-wheel-helly.md): use a common factor divisible by all primes through the number of addresses except 3 and p. This preserves the fixed ratio and both local hits, permutes the designated wheel, and makes every proper subfamily admissible at every wheel.

## Exact finite replay

```js
const wanted=[47,1223,1609,5399,13297,15551,15767,16657,17881,18287,25439,27791];
const a=[1311,15000,14353,13872,13225,12744,12097,11616,10969];
function prime(x){for(let d=2;d*d<=x;d++)if(x%d===0)return false;return x>1;}
function pow(x,n,p){let y=1;x%=p;while(n){if(n&1)y=y*x%p;x=x*x%p;n>>=1;}return y;}
const observed=[];
for(let p=19;p<=30000;p+=2)if(prime(p)){
 const sq=x=>pow((x%p+p)%p,(p-1)/2,p)===1;
 if(!(sq(2)&&sq(3)&&(sq(5)!==sq(7))&&a.every(sq)))continue;
 observed.push(p);
 const marker=sq(5)?7:5, same=x=>sq(x)===sq(-1311);
 const stem=new Set([0,...a.slice(1).map(x=>(-x%p+p)%p),
  ...Array.from({length:8},(_,i)=>(-(i+1)*1311%p+p)%p)]);
 const marks=Array.from({length:p-1},(_,i)=>i+1).filter(x=>same(x)&&!stem.has(marker*x%p));
 const hits=new Uint8Array(p);
 for(const x of stem)hits[x]++;
 for(const E of marks)for(let j=1;j<=8;j++)hits[j*E%p]++;
 if(marks.length!==(p-3)/2||hits.some(w=>!w)||marks.some(E=>hits[marker*E%p]!==1))throw Error(p);
}
if(String(observed)!==String(wanted))throw Error(observed);
```
