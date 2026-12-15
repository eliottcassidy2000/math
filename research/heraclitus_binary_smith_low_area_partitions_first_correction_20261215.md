# The low-area edge of binary Smith words is counted by partitions

[Gauss's coprime dictionary](https://github.com/eliottcassidy2000/math/blob/986f7b13e012969e1307e7ecee35de4c465d9e84/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) identifies the area deficit from the mechanical word with the genus of a numerical semigroup containing both k and n−k. Near the mechanical (maximum-area) word the numbers are unrestricted numerical-semigroup counts in the stable range. The **opposite edge**, near the minimum-area word, instead starts with ordinary partition numbers, and the first correction is exact.

Let a=min(k,n−k), b=max(k,n−k), with 3≤a<b and gcd(a,b)=1. Put m=floor(a/2), let p(h) be the ordinary partition number, and let h count the number of area units **above the minimum**. Then the number of marked words is
```
    p(h),                                    0 ≤ h ≤ m,
    p(m+1) − 1 − [a even and b=a+1],          h=m+1.
```
The minimum area itself is k(k−1)/2. The first excluded partition is always the row lying along the larger generator b. A second one, the column along a, is excluded exactly for the consecutive even-smaller-generator case. For example, with (a,b)=(8,9), the first five positive coefficients are 1,2,3,5,5, whereas for (8,11) they are 1,2,3,5,6. These are counts of marked binary cyclic orders in the model, not a count of isomorphism classes or a theorem about Project 11’s particular quotient.

## Reflecting the added gaps

Put T=⟨a,b⟩. Its Frobenius number is F=ab−a−b and its genus is g₀=(a−1)(b−1)/2. To verify both, write any integer uniquely as i b+j a with 0≤i<a and j∈Z. It is in T iff j≥0. Since F=(a−1)b−a, reflection at F sends (i,j) to (a−1−i,−1−j). In particular exactly one of t,F−t is in T for 0≤t≤F. Let U⊇T be a numerical semigroup and put
```
    I={F−g : g∈U∖T}.
```
This reflects each added gap to an element of T less than F. Its cardinal h=g₀−genus(U) is the area above minimum by Gauss's correspondence. The formula for minimum area follows by subtracting g₀ from the mechanical area (k−1)(n−1)/2, or by using the sorted word with all ones last.

For later use, the exact intrinsic condition on a finite I⊂[0,F)∩T is twofold:
1. it is a lower ideal for T-addition: if t∈I, u∈T and t−u∈T, then t−u∈I;
2. for every t₁,t₂∈I with t₁+t₂−F∈T, one has t₁+t₂−F∈I.

For the first, adding u∈T to a newly added gap F−t creates a gap of T exactly when t−u∈T. For the second, apply the same reflection to the sum of two new gaps. Negative reflected values mean the sum exceeds F and already lies in T. These two tests give closure, and cofiniteness is automatic. The second test is essential: not all lower ideals give additive closures.

## Why partitions work, and where they first fail

If I is a lower ideal of size h and t=i a+j b belongs to it, one may subtract the two generators one at a time; this gives at least i+j+1 distinct elements of I. Thus t≤(h−1)b. For h≤m+1 this is less than F and less than ab. Below ab an element has a unique representation in nonnegative a,b coordinates, so the lower ideals here correspond exactly to Ferrers diagrams of h cells in N². Conversely each such diagram maps injectively to a lower ideal: to check t−u∈T, represent u and t−u and add the representations, which by uniqueness must give the diagram coordinates of t. No gap is lost in the coordinate change.

For h≤m, twice the largest address is less than F. The second condition is vacuous, giving p(h). For h=m+1, a diagram that is not a single row or column has i+j≤m−1 at every cell (having i+j=m with i,j both positive would already force more than m+1 cells). Its largest address is at most (m−1)b, still giving twice that address less than F. Only two diagrams need any check.

- **Row along b.** At t₁=t₂=mb the reflected sum is a if a is odd, and a+b if a is even. Both are in T but neither lies on the b row. This diagram always fails.
- **Column along a.** If a is odd, the largest reflected sum is negative unless b=a+1. In that exceptional case it is 1, which is not in T, and every other reflected sum is negative (lower by at least a). So the column still works. If a is even, the largest reflected sum is nonnegative only when b=a+1: indeed b≤a+2+2/(a−1) would be required, and a+2 is not coprime to even a. For b=a+1 the largest reflected sum is b, which is in T but not on the a column. This is the only second failure.

For a=2 an oversemigroup containing 2 is determined by its least odd member, so there is one word per attainable genus; this degenerate case is separate from the partition regime. The complementary [exact-period support theorem](https://github.com/eliottcassidy2000/math/blob/07bb7d80f07c723d00667ae20d7137448d74bb13/research/marked-smith-binary-all-deficits-at-exact-period.md) tells which deficits occur even for noncoprime density, but does not give these multiplicities. Here the Ferrers diagram is a genuine lower ideal and the two-new-gaps closure condition is what breaks the naïve partition count.

## Exact independent replay

The replay works on the semigroup elements directly, adding missing elements in descending order and checking actual additive closure. Any final extension can be reached this way, since every sum involving a new positive element exceeds it. This does not assume the partition dictionary when enumerating the extensions.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let cases=0,checks=0;
for(let a=3;a<=15;a++)for(let b=a+1;b<=a+9;b++)if(gcd(a,b)===1){
 const F=a*b-a-b, m=Math.floor(a/2), S=Array(F+1).fill(false);S[0]=true;
 for(let i=1;i<=F;i++)S[i]=(i>=a&&S[i-a])||(i>=b&&S[i-b]);
 const gaps=S.flatMap((t,i)=>t?[]:[i]);
 let curr=new Map([["",[]]]);
 const p=Array(m+2).fill(0);p[0]=1;
 for(let i=1;i<=m+1;i++)for(let j=i;j<=m+1;j++)p[j]+=p[j-i];
 for(let h=1;h<=m+1;h++){
  const next=new Map;
  for(const added of curr.values()){
   const D=[...S];for(const g of added)D[g]=true;
   const min=added[0]??F+1;
   for(const g of gaps)if(g<min){
    let ok=true;
    for(let j=1;j+g<=F;j++)if(D[j]&&!D[g+j]){ok=false;break;}
    if(g+g<=F&&!D[g+g])ok=false;
    if(ok){const Z=[g,...added];next.set(Z.join(","),Z);}
   }
  }
  const missing=h===m+1 ? 1+Number(a%2===0&&b===a+1):0;
  if(next.size!==p[h]-missing)throw Error(JSON.stringify({a,b,h,got:next.size,want:p[h]-missing}));
  curr=next;checks++;
 }
 cases++;
}
console.log({cases,checks});
```
