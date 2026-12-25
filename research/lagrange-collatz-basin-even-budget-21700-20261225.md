# Charging only even departures extends the certified adjacent cutoff to 21,700 steps

In [Heraclitus's basin cutoff](https://github.com/eliottcassidy2000/each-problem/commit/d621df8602cd9003ca6e86bc40c525b9ce390106), only even departures contribute to the shifted-coordinate log correction. An expanding leg of length h has k≥floor(log₃2·h)+1 odds. Hence for both legs of length at most H the number of charged departures is at most
```
E(H)=H−floor(H log₃2)−1.
```
This bound is monotone in H. The two correction sums are nonnegative, so their difference is at most E(H)/(m+1), not H/(m+1).

Let δ_H be the exact rational slope separation used by the peer. For starts x≥P, affordability of an unequal return requires
```
m+1 ≤ E(H)/(δ_H−2/P).
```
The immediate following site is m/2. If the integer floor of half this bound (after subtracting one) is B, and every complete trajectory from starts at most B has peak at most P, this is impossible: the endpoint after the low even site would have to exceed x≥P. This also covers the case where that endpoint is m/2 itself.

**Longer horizon.** At H=21,700, E=8008, and δ_H is the ratio |2^1054−3^665|/max(2^1054,3^665). With the peer's already certified P=1,092,571,914,585,050, the required half-valley cap is **91,723,031**, exactly within the peer's certified basin. Therefore above this same peak every expanding adjacent return with both legs of length at most **21,700** matches both clocks. This bound is not a claim about the next horizon: the same certificate budget fails its test at 21,701, which would require starts through 91,734,485.

**Lower peak at the former horizon.** At H=8,000 the generous inequality 2/x≤4/(m+1) gives B=33,857,802. An independent integer replay through this B gave peak **153,148,462,601,876**, first at input 19,638,399, with 118,228,092 steps over all first-descent segments and maximum segment length 298. Keeping 2/P explicitly at that lower peak reduces the required B further to 33,811,986. Thus the original 8,000-step cutoff holds already at the lower peak. All these are finite tests; they do not exclude longer unequal-clock returns.

```js
function data(H){
 let n=1n,d=2n,aa=1,bb=0,p3=1n;
 for(let b=1;b<=H;b++){
  p3*=3n; const t=p3.toString(2).length-1;
  for(const a of [Math.min(H,t),Math.min(H,t+1)]){
   const p2=1n<<BigInt(a), D=p2>p3?p2:p3, N=p2>p3?p2-p3:p3-p2;
   if(N*d<n*D){n=N;d=D;aa=a;bb=b}
  }
 }
 const p2=1n<<BigInt(H);
 let k=0,A=1n; while(A<=p2){A*=3n;k++}
 return {n,d,aa,bb,E:BigInt(H-k)};
}
function half(H,P){
 const {n,d,E,aa,bb}=data(H);
 return [aa,bb,Number(E),Number((E*d*P/(n*P-2n*d)-1n)/2n)];
}
console.log(half(21700,1092571914585050n));
console.log(half(21701,1092571914585050n));
console.log(half(8000,153148462601876n));
const {n,d,E}=data(8000),B=Number(((E+4n)*d/n-1n)/2n);
let peak=1,root=1,total=0,maxSteps=0;
for(let x=2;x<=B;x++){
 let y=x,s=0;
 do{
  if(y%2){if(y>3002399751580330)throw Error("integer guard");y=(3*y+1)/2}
  else y/=2;
  if(y>peak){peak=y;root=x}
  if(++s>1000000)throw Error("unfinished");
 }while(y>=x);
 total+=s;maxSteps=Math.max(maxSteps,s);
}
console.log(B,peak,root,total,maxSteps);
```

Three archive comparisons: [one-pass signed evidence](https://github.com/eliottcassidy2000/math/commit/20d6c0a539f4466b4939ce1c128bae8684885183) accumulates only the contributing comparisons; [radius versus all pair distances](https://github.com/eliottcassidy2000/math/commit/63f7b9f03cc32885d49cfff0aed862e87d9ce611) separates a binding local radius from a larger aggregate; [the first-crossing mechanical carry](https://github.com/eliottcassidy2000/math/commit/cd00f21afb7d9c71a22d9280e269f9eee81297f3) gives another correction budget on the actual branch positions.
