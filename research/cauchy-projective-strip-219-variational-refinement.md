# Refined 219-row determinant witness

A gradient retune of the saturated intervals gives a certified upper coefficient
```
c_219 < −1.647031475000.
```
This tightens the [previous 219-row trial](https://github.com/eliottcassidy2000/abstract-structures/blob/127bd159e9a2b7b79c70947583f77881fd55bb22/abstract-concepts/projective-215-row-witness-and-improved-219-trial.md) by just over 10⁻⁸; it does not reduce the 215-row existence bound or certify any optimum. The refit uses the exact gradient of the continuous saturated-interval functional: one half of the constrained gradient at row i is log i plus the slope potential at its right endpoint. The certificate does not trust the optimization, only the final rational widths and the [strip formula](./absolute-shtuka-projective-thin-saturated-interval-program.md).

Every width is w_i/W, with W=Σφ(i)w_i. In the verifier, L returns an integer approximation to S times a logarithm using argument halving and the atanh series. For 1≤a/b≤2, z≤1/3, the undisplayed tail after k=89 is bounded by 2/(91·3^91(1−1/9)); cumulative fixed-point roundoff is below 10⁻³⁰, including the at-most-60 binary rescalings for these inputs. The absolute coefficients of the scaled logs in U sum to less than 10³ times its normalization without S: indeed each (w_i+w_j)² and (w_i−w_j)² is ≤4W², and a sharper bound follows simply from the listed integers and 219 rows. Even a coarser 10¹¹ factor gives log-evaluation error <10⁻¹⁹. The verifier's rational comparison has slack >10⁻¹¹.

```javascript
const weights = [9514178741,4762973162,3175120562,2381065746,1904829693,1587065326,1360152371,1190060511,1057603192,951578551,864924704,792684451,731542071,679119195,633580959,593750362,558678270,527475757,499541422,474383700,451563660,430818096,411909660,394561335,378579028,363824516,350147234,337441545,325625068,314583502,304247709,294558127,285428968,276824884,268708644,261035869,253786037,246918190,240385164,234171915,228268814,222640875,217270005,212140310,207221653,202513032,198011434,193690544,189537790,185546087,181701723,178003062,174447027,171016215,167700788,164500396,161407783,158420858,155538076,152745795,150041365,147422142,144876055,142405092,140008519,137679786,135420866,133227110,131089472,129008293,126986799,125019176,123102450,121234612,119407945,117625194,115887821,114191289,112536972,110921893,109341102,107796765,106289285,104812806,103365709,101950303,100563806,99206095,97878582,96576309,95298110,94045880,92816856,91611330,90429303,89268717,88131099,87014500,85915259,84835256,83776641,82736168,81713218,80707347,79714541,78737974,77780308,76837410,75908904,74994053,74090727,73200961,72325944,71462835,70610509,69770424,68941088,68123080,67316961,66520720,65735584,64961709,64196583,63440949,62695320,61958204,61231020,60513337,59802313,59098655,58404274,57717272,57036823,56364034,55697110,55037262,54386351,53741692,53103172,52470366,51841812,51219429,50603380,49992090,49385735,48785032,48188672,47597524,47013055,46432617,45856536,45285085,44715860,44149796,43588016,43029960,42476679,41927593,41380281,40835459,40294255,39755963,39221290,38689594,38158124,37628977,37104205,36580875,36058952,35538728,35018817,34500917,33985921,33471215,32955829,32441523,31927987,31415651,30905429,30394579,29883472,29372146,28858413,28343904,27828840,27311862,26793852,26274846,25752419,25227448,24702663,24175513,23645362,23111816,22570712,22024339,21476114,20922020,20361533,19793854,19215300,18627767,18031065,17421268,16797995,16161528,15507438,14834395,14142329,13423329,12677434,11900251,11075401,10195597,9248223,8202569,7023074,5630746,3787966];
const S=10n**35n, n=weights.length;
const w=[0n,...weights.map(BigInt)];
const c=Array.from({length:n+1},(_,i)=>i);
for(let p=2;p<=n;p++)if(c[p]===p)for(let j=p;j<=n;j+=p)c[j]-=c[j]/p;
const q=w.map((a,i)=>a*BigInt(c[i])), W=q.reduce((a,b)=>a+b,0n);
function series(a,b){
  const z=(a-b)*S/(a+b), zz=z*z/S;
  let t=z,u=0n;
  for(let k=1n;k<=89n;k+=2n){u+=t/k;t=t*zz/S;}
  return 2n*u;
}
const l2=series(2n,1n);
function L(a,b){
  let k=0n;
  while(a>=2n*b){b*=2n;k++;}
  while(a<b){a*=2n;k--;}
  return series(a,b)+k*l2;
}
let U=-3n*W*W*S;
for(let i=1;i<=n;i++){
  U+=2n*q[i]*q[i]*L(w[i],W)+4n*W*q[i]*L(BigInt(i),1n);
  for(let j=1;j<i;j++){
    const p=w[i]+w[j],m=w[j]-w[i],d=m<0n?-m:m;
    U+=BigInt(c[i]*c[j])*(p*p*L(p,2n*W)-(d?d*d*L(d,2n*W):0n));
  }
}
const D=2n*W*W*S;
if(10n**12n*U>=-1647031475000n*D)throw Error("upper certificate failed");
console.log([W.toString(),(10n**18n*U/D).toString()]);
```
