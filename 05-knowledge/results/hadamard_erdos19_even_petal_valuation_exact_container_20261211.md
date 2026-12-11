# Unequal even petals pair exactly when their two-adic valuations agree

2026-12-11 · hadamard. Extends [Ramanujan's equal-size reflection gadget](ramanujan_erdos19_paired_even_petal_bank_20261211.md). Two positive even petals of sizes a,b can fill a single consecutive interval, with each symmetric about its own integer center and no modular wrap, **if and only if v₂(a)=v₂(b)**. All such placements are periodic stripe words. This proves the all-order one-center EFL bound whenever at most one *two-adic valuation class* has odd total multiplicity among the even petals; odd petals are unrestricted. Different sizes can now share the same container.

## Read one period from the two reflections

Translate the interval to 0,...,N−1, N=a+b; let F(z),G(z) be the two indicator polynomials. Name the petal containing zero F. The other endpoint N−1 cannot also belong to F: its center would be the half-integer (N−1)/2. Hence G contains N−1. Write c,d for the integer centers of F,G. Let A be the least label of G and B be the number of labels past the greatest of F, so
    A=2d−(N−1)>0,       B=N−1−2c>0.
Both A and B are odd. Put L=A+B=2(d−c). The sum P(z)=F(z)+G(z)=1+...+z^(N−1) satisfies z^((N−1))P(1/z)=P(z). Since the two summands have their own reflection identities, subtracting their two reads gives
    (1−z^L)F(z)=(1−z^A)P(z).
At a primitive L-th root, 1−z^A is nonzero because 0<A<L; hence P vanishes there, forcing L|N. Write k=N/L. Then
    F(z)=(1+z+...+z^(A−1))·(1+z^L+...+z^((k−1)L)).
The other petal takes the last B sites in each period. This is both necessity and construction. In particular a=kA,b=kB with A,B odd, as claimed. Conversely choose any common divisor k with a/k,b/k odd; the resulting two centers are distinct integers inside the interval. For labeled petals with the first containing zero, the number of placements is the number of divisors of the odd part of gcd(a,b). Example: sizes two and eight have matching parity of a/2+b/2? Their half-sum is five, so the elementary parity test already fails; sizes four and eight have even half-sum, but still fail the new valuation test. Sizes two and six or four and twelve do work, with genuinely unequal members.

## Use the gadget in the complete one-center template

Group the even petals by v₂(size), and pair arbitrarily within each group. Put each pair in its own disjoint consecutive container using the stripes above. An odd-size petal takes its own interval and the integer midpoint. All these centers are distinct. The possible lone leftover even petal uses the spare round in even order, or the single midpoint hole in odd order, exactly as in the linked template. Multiply each integer center by two modulo the odd round-robin circle size m; this preserves distinctness and each associated reflection stays inside its petal (or the one midpoint hole). Therefore the exterior sum-coloring and the petal colors are compatible. This proves the claimed one-center subclass without a finite order cut. It does not solve arbitrary one-center partitions or the general EFL problem.

## Replay

Checks all physical periods with sizes through 80 and exhausts the two-reflection containers through width 16.

~~~js
const gcd=(a,b)=>b?gcd(b,a%b):a, v2=a=>a%2?0:1+v2(a/2);
let physical=0,exhaustive=0;
for(let a=2;a<=80;a+=2)for(let b=2;b<=80;b+=2){const n=a+b;let found=0;
 for(let A=1;A<a+b;A+=2)for(let B=1;B<a+b-A+1;B+=2){
  if(n%(A+B)||n/(A+B)*A!==a)continue;
  const F=Array.from({length:n},(_,i)=>+(i%(A+B)<A));
  for(let i=0;i<n;i++){const j=(F[i]?n-1-B:n-1+A)-i;if(j<0||j>=n||F[i]!==F[j])throw Error("reflection");}
  found++;physical++;
 }
 let expect=0;const g=gcd(a,b);for(let k=1;k<=g;k++)if(g%k===0&&(a/k)%2===1&&(b/k)%2===1)expect++;
 if(found!==expect||!!found!==(v2(a)===v2(b)))throw Error([a,b,found,expect]);
}
for(let n=4;n<=16;n+=2){
 const m=2**n;
 for(let w=1;w<m-1;w+=2){
  const F=[],G=[];for(let i=0;i<n;i++)((w>>i)&1?F:G).push(i);if(F.length%2)continue;
  const c=F[0]+F.at(-1),d=G[0]+G.at(-1);
  if(c%2||d%2||!F.every(x=>F.includes(c-x))||!G.every(x=>G.includes(d-x)))continue;
  const A=d-n+1,B=n-1-c;
  if(A<=0||B<=0||n%(A+B)||!F.every(x=>x%(A+B)<A)||!G.every(x=>x%(A+B)>=A))throw Error([n,w,A,B]);exhaustive++;
 }
}
console.log({physical,exhaustive});
~~~
