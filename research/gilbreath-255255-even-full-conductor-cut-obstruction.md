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
