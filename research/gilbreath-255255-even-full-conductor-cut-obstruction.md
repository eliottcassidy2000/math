# The 255,255 mark still has a full-conductor blind spot after every odd mode is known

Use the [marked cut and its proper-CRT blindness](gilbreath-full-conductor-blind-spot-in-proper-wheel-margins.md), with W=255255, six prime factors, 92160 unit labels and N=345744867380 starts. The specified cutoff is B*=172872095063. The [proper-wheel route check](https://github.com/eliottcassidy2000/each-problem/blob/60635dc1cc0d83d373f6218214d41e949bec7d5a/gilbreath/three-loss-proper-wheel-route-cuts-and-full-conductor-blindness.md) is a separate necessary condition. Neither witness below passes it; this note isolates what is invisible about the *specified* large-wheel mark.

With u=p/4 mod W, on unit labels the mark A is exactly
```
A = upper half [127628,255255)
    + add [1,5141) − remove [127628,132768).
```
The two short strips contain 1851 and 1860 units. Thus on symmetric histograms h(u)=h(−u), the upper-half count is exactly N/2, and all uncertainty is a difference of counts on those two strips. For the cutoff to hold this difference must be at least −338627.

## Odd and even primitive spectra

Write Jg(u)=g(−u) and P=product_(p|W)(I−E_p), where E_p averages over the unit-coordinate at p. They commute. In uniform L² of the unit labels the essential mark P1_A has exact squared norms
```
even:    12476543 / 4246732800   = 0.0029379157078…
odd:   1142488649 / 8493465600   = 0.1345138372021…
```
Hence the odd sector has about 97.86% of the full-conductor energy, but the smaller even sector alone can change the cutoff decision. Odd and even refer to multiplicative characters at −1, not to the integer parity of representatives.

## Two symmetric integer witnesses crossing the cutoff

Start with 3751571 copies of each unit (this part contributes 172838627541 to the mark). Add 42010 copies at each of 122488 and −122488, both outside A, to make the total N. Call the histogram h₀. Let b=φ(W)P1_A and y=b+Jb. The integer array y has all proper margins zero, is even, lies between −30252 and 30252, and adds exactly 49906172 to the A-count. Thus h₁=h₀+y is nonnegative with the same total, the same proper margins and the same **entire odd spectrum** (zero in both), yet its mark count is 172888533713, above B*. The first histogram is below B*. The short even correction, not unseen odd bias, distinguishes them. These are abstract count arrays, not prime blocks or a solution of Gilbreath.

## Replay

```js
const ps=[3,5,7,11,13,17], W=255255, n=92160;
const a=new Int32Array(n);
const A=u=>+(u>=132768||u<5141);
let low=0,mid=0;
for(let u=1;u<W;u++) if(ps.every(p=>u%p)){
 let k=0;for(const p of ps)k=k*(p-1)+(u%p-1);a[k]=A(u);
 low+=+(u<5141);mid+=+(u>=127628&&u<132768);
}
const b=a.slice();let s=n;
for(const p of ps){
 const d=p-1;s/=d;
 for(let i=0;i<n;i+=s*d)for(let j=0;j<s;j++){
  let m=0;for(let z=0;z<d;z++)m+=b[i+j+z*s];
  for(let z=0;z<d;z++){const k=i+j+z*s;b[k]=d*b[k]-m;}
 }
}
let even=0n,odd=0n,gain=0,lo=0,hi=0;
for(let i=0;i<n;i++){
 const y=b[i]+b[n-1-i],z=b[i]-b[n-1-i];
 even+=BigInt(y)**2n;odd+=BigInt(z)**2n;gain+=a[i]*y;
 lo=Math.min(lo,y);hi=Math.max(hi,y);
}
const D=4n*BigInt(n)**3n;
if(even*4246732800n!==D*12476543n||odd*8493465600n!==D*1142488649n)throw "norm";
if(low!==1851||mid!==1860||gain!==49906172||lo!==-30252||hi!==30252||
 A(122488)||A(W-122488))throw "cut";
```

## Sharp support costs in the separate reflection sectors

The [unrestricted sharp trade](gilbreath-wheel-blind-trade-minimum-support.md) touches 64 residues and moves 32 integer occurrences. Requiring even reflection parity leaves that optimum unchanged. Requiring odd parity doubles it: **128 residues and 64 occurrences**, and the named mark can still change by exactly one at either optimum.

For any nonzero proper-margin trade in k factors, each nonempty coordinate slice is a nonzero proper-margin trade in k−1 factors and each active axis has at least two values. Induction gives 2^k support, and integer zero total gives half as many occurrences moved. A reflection eigenvector has every axis projection invariant under negation. Since every unit-coordinate negation is fixed-point free, the projection has even size. If every axis uses two values, they are antipodal, and all two-value lines enforce opposite signs; the only nonzero array is the entire antipodal box with its checkerboard, with reflection sign (−1)^k. For k=6 an odd trade therefore needs at least four active values on some axis, giving 4·2^5 by the same slice bound.

For the even witness take local differences δ_1−δ_(-1) on every axis; the marked increment is −1. For the odd witness take δ_1+δ_(-1)−δ_2−δ_(-2) at modulus 5, and δ_a−δ_(-a) on 3,7,11,13,17 with respective a=(1,2,5,4,7). The marked increment is again −1. These assertions are checked by summing products of the local coefficients on u=1,…,W−1:
```js
const P=[3,5,7,11,13,17],W=255255, T=[1,1,2,5,4,7];
let tally=[0,0],supp=[0,0];
for(let u=1;u<W;u++){
 let e=1,o=1;
 for(let j=0;j<P.length;j++){
  let p=P[j],v=u%p,t=T[j];
  e*=+(v===1)-+(v===p-1);
  o*=j===1 ? +(v===1||v===p-1)-+(v===2||v===p-2) : +(v===t)-+(v===p-t);
 }
 supp[0]+=!!e;supp[1]+=!!o;
 if(u<5141||u>=132768){tally[0]+=e;tally[1]+=o;}
}
if(supp.join()!=="64,128"||tally.join()!=="-1,-1")throw [supp,tally];
```
