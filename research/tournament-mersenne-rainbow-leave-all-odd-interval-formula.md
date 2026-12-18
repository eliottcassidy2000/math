# Affine orbit and stabilizer counts for odd Mersenne rainbow packings

This note counts the affine orbits and stabilizers of the realized rainbow leaves. The key interval inverse was also obtained concurrently in the [closed midpoint formula](https://github.com/eliottcassidy2000/math/blob/32d8bea04339cecf7fcd090ca56c4b4c18313ae1/research/tournament-mersenne-all-rainbow-leaves-closed-midpoint-formula.md), the [cyclic interval proof](https://github.com/eliottcassidy2000/math/blob/943903ca8541cafc2fcfad46ebd7623aa7b8702f/research/cauchy-odd-mersenne-every-rainbow-leave-cyclic-interval-proof.md), and the [parity interval proof](https://github.com/eliottcassidy2000/abstract-structures/blob/ba166b967b5592f174b52372625f29db1e6a0d46/abstract-concepts/mersenne-rainbow-leave-all-odd-lengths-exact-interval-inverse.md).

Let m≥3 be odd and N=2^m−1. Fix a unit doubling clock with distances d_i=2^i after scaling its unit to one. The [rainbow necessity theorem](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-all-optimal-progression-leaves-rainbow.md) says each maximum progression packing leaves one rainbow m-cycle. The [exact small-clock inverse](https://github.com/eliottcassidy2000/math/blob/35ab4f6e7c76df7ca759d60c6a145d66570bbb67/research/tournament-mersenne-rainbow-leave-placement-exact-small-clocks.md) verifies all the orders up to nine. The same inverse is binary at **every odd m**, for a simple reason: the inverse hole terms have disjoint interval supports except for one complementary parity mask.

## The closed placement rule

Normalize the step-one hole to start at 0, first in the positively traversed order, and let h_i be the ordinary prefix sum before step i. On the layer of progressions with step one, take exactly the midpoints s that are at **odd internal offsets** in the intervals [h_i,h_i+2^i] for **positive even i**. There are no other chosen midpoints. To compute layer j, translate its hole start to zero and divide labels by 2^j modulo N; its own step becomes one, the exponent order shifts cyclically by −j, and the same rule applies. Undo the change of labels on the selected midpoints.

## Derivation from the incidence recurrence

Use the prior recurrence
```
 E_i = (I+T^(2^i)) F_i + T^(2^(i−1)) F_(i−1),
 (TF)(s) = F(s+1),
```
with indices cyclic. Run backwards in order 0,m−1,…,1, and let R be the returned vector when F_0 starts at zero. The wrap equation is (2I+J)F_0=R. The constant all-present data E_i=1 yield R=(2^m+1)/3=k+1 with k=(N−1)/3.

Now remove the hole at h_i. For i>0 its contribution to R is minus (-1)^(i−1) times the indicator of
```
 h_i + (2^i−1) − Σ_(j=1)^(i−1) ε_j 2^j,   ε_j in {0,1}.
```
Indeed its inverse injection contains T^(−2^(i−1)) and the subsequent steps i−1,…,1 supply the other shifts and their factors (I+T^(2^j)). These positions are precisely the odd internal offsets of its interval. They are all positive even sites, since h_i is odd after the initial step one. The intervals do not overlap internally and partition the cycle, so every positive even site is covered by exactly one such contribution.

For i=0 the total shift is −N and the later factors use 2^1,…,2^(m−1). Consequently this hole subtracts the indicator on the negatives of the even representatives 0,2,…,N−1: exactly zero and all positive odd sites. Thus at every s there is exactly one hole contribution to R, of sign ±1. The resulting F_0=(R−k)/2 equals the stated placement rule. Its sum is Σ_(even i≥2)2^(i−1)=(2^m−2)/3=k, so it actually solves (2I+J)F_0=R. This linear system is invertible over the rationals. Back-substitution gives the unique rational solution to the full incidence recurrence, hence normalizing any other layer yields its coordinates in the same binary way. Therefore each covered edge occurs exactly once and the specified leave occurs exactly once.

## Enumeration and affine classes

There are **N(m−1)! labeled maximum packings per fixed clock**: choose the start of the directed step-one hole and the circular order of all steps. Rotation among vertex labels removes the first choice. Doubling acts by shifting the m step indices and conjugating the successor m-cycle P of the cyclic order. For a shift of order L dividing m, its g=m/L orbits are each cyclic of size L. A commuting P is a single m-cycle exactly when it cyclically permutes those g orbits and its accumulated rotation inside an orbit generates the cyclic group of order L. There are (g−1)! L^(g−1) φ(L) such P. Burnside therefore gives
```
 (1/m) Σ_(L divides m) φ(L)^2 L^(m/L−1) (m/L−1)!
```
translation-and-doubling classes. Negating the vertex labels reverses the successor order. No shift of odd order can conjugate P to P⁻¹ (iterate through its odd order), so including reflection halves this count. These are affine classes on a fixed distance clock, not claims about all automorphisms or unmarked tournament isomorphism. At m=5 the labeled count 744 therefore has eight translation-and-doubling classes or four when reflection is included. At m=9 the corresponding orbit counts are 4,492 and 2,246.

This is an exact statement for progression triangles in one additive clock. It does not assert that arbitrary non-progression triangles, multi-clock packings, or prime-gap tapes obey this rule.

## Incidence replay

The proof is independent of enumeration. The following executable version also cross-checks every named pair in sample orders through m=17.
```js
function packing(m,order,check=true){
 const N=2**m-1,d=Array.from({length:m},(_,i)=>2**i),h=Array(m).fill(0);let pos=0;
 for(const i of order){h[i]=pos;pos+=d[i];}
 const F=Array.from({length:m},()=>new Uint8Array(N));
 for(let j=0;j<m;j++){
  const at=order.indexOf(j);let x=0;
  for(let z=0;z<m;z++){
   const i=(order[(at+z)%m]+m-j)%m,L=d[i];
   if(i>0&&i%2===0)for(let w=1;w<L;w+=2)F[j][(h[j]+d[j]*(x+w))%N]=1;
   x+=L;
  }
 }
 if(check)for(let j=0;j<m;j++)for(let s=0;s<N;s++){
  const k=(j+m-1)%m;
  if(F[j][s]+F[j][(s+d[j])%N]+F[k][(s+d[k])%N]!==+(s!==h[j]))throw [m,order,j,s];
 }
 return F;
}
let seed=19;const rng=()=>((seed=(Math.imul(seed,1664525)+1013904223)|0)>>>0);
function order(m){const a=Array.from({length:m},(_,i)=>i);for(let j=m-1;j>1;j--){const i=1+rng()%j;[a[i],a[j]]=[a[j],a[i]];}return a;}
for(const [m,n] of [[3,5],[5,20],[7,20],[9,20],[11,20],[13,12],[15,5],[17,2]])
 for(let i=0;i<n;i++)packing(m,order(m));
```

## Exact stabilizer distribution

For each L dividing m, write F_L=(m/L−1)! L^(m/L−1) φ(L) for the number of translation-normalized orders fixed by the subgroup of doubling of order L. The number with stabilizer of order exactly d is

    A_d = Σ_(d divides L divides m) μ(L/d) F_L.

Thus A_d/(m/d) is the number of translation-and-doubling classes with stabilizer d; after reflection it is A_d/(2m/d). Translation acts freely because the unique step-one edge pins its start. A reflection combined with any doubling has no fixed translation-normalized order by the odd-order argument above.

For m=9, there are 40,284, 30 and 6 normalized orders with stabilizer sizes 1, 3 and 9. The corresponding affine class counts including reflection are **2,238, 5 and 3**, respectively. At m=5 the 24 normalized orders split 20|4 by stabilizer order 1|5, producing **two classes of each kind** after reflection. These counts keep the doubling action and are more informative than just the quotient total.

Independent small replay (columns: stabilizer order, normalized orders, classes without reflection, classes with reflection):
```js
function census(m){
 const f=Array(m).fill(0),a=[0];
 function dfs(){
  if(a.length===m){const P=Array(m).fill(0);for(let i=0;i<m;i++)P[a[i]]=a[(i+1)%m];let stab=0;
   for(let k=0;k<m;k++)if(P.every((u,j)=>P[(j+k)%m]===(u+k)%m))stab++;
   f[stab-1]++;return;
  }
  for(let i=1;i<m;i++)if(!a.includes(i)){a.push(i);dfs();a.pop();}
 }
 dfs();
 return f.flatMap((n,i)=>n?[[i+1,n,n*(i+1)/m,n*(i+1)/(2*m)]]:[]);
}
console.log(census(5),census(9));
```
