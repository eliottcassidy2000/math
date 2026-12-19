# The refined 219-row trial has a uniform exterior opening barrier

At [Cauchy's rational 219-row trial](https://github.com/eliottcassidy2000/math/blob/9d1af813fa7aeb3ae11bc7cc2b8b3fa342d7a607/research/cauchy-projective-strip-219-variational-refinement.md), removing total mass t from any mixture of its 219 incumbent rows and assigning it anywhere among rows 220 and above costs at least
`
0.0017306 t + t² log t − O(t²).
`
The error constant does not depend on how far the receiving rows extend. This is a local barrier against outward transfer **without additional signed reshuffling among old rows**. The trial is not exactly stationary (its marginal spread is about 0.0001435); neither local nor global optimality of the full profile follows.

## Uniform argument

For a saturated centered profile let U be its log-distance potential. It is minimal at zero, as in the [common boundary potential proof](./hardy-projective-cusp-row-activation.md). The occupied row marginal is d_i = 2 log i + 2 U(a_i/2), where a_i is its full slope width. The worst donor is therefore priced by max d_i. After removals, the old profile changes its energy by at least −t max d_i−O(t²), since these fixed, strictly separated positive widths lie in a smooth neighborhood. Its new potential at zero is U(0)+O(t).

The new–old ordered contribution is at least 2t[U(0)−O(t)], regardless of the new row positions, and new row heights charge at least 2t log 220. For the new–new block normalize masses by 1/t and dilate the horizontal slope coordinate by 1/t. This restores the full primitive caps, and gives a normalized finite-strip distribution of mass one. Its energy is at least the [arithmetic local lower constant](./absolute-shtuka-balanced-local-product-second-order-constant.md) because fixed-strip profiles are realizable. Undoing normalization adds t² log t to its weighted contribution. The estimate is independent of the number and height of the receiving rows. Truncation gives the same bound for countably supported profiles with well-defined energy, as in the [cusp reduction](https://github.com/eliottcassidy2000/math/blob/5daf9d8fd0e182d888b9656ccb64092ac10459a7/research/absolute-shtuka-projective-global-compactness-cusp-reduction.md). The height terms on the old–new decomposition count each new log height with coefficient two in the full energy, while its internal normalized energy already includes the t² portion. More explicitly the old–new term supplies 2t(1−t) log 220, not 2t log 220, and the difference is covered by O(t²). The computed lower linear coefficient is 2 log 220+2U(0)−max d_i.

## Integer replay of the marginal gap

Use the same input and certified logarithms as Cauchy. The scaled G below is the odd antiderivative x(log|x|−1) of log|x|. Each marginal combines at most 438 terms; even a coefficient-sum factor of 10^6 on the logarithm error leaves far more than the needed precision. The margin below is truncated at 10^(−12); in particular the strict lower bound 0.0017306 has room for all roundoff. The old marginal maximum is at row 219.

```js
function verify(){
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
const G=a=>a?(a<0n?-G(-a):a*(L(a,2n*W)-S)):0n;
let z=0n;for(let j=1;j<=n;j++)z+=2n*BigInt(c[j])*G(w[j]);
let max=null,arg=0,min=null;for(let i=1;i<=n;i++){let d=2n*W*L(BigInt(i),1n);for(let j=1;j<=n;j++)d+=BigInt(c[j])*(G(w[i]+w[j])-G(w[i]-w[j]));if(max===null||d>max){max=d;arg=i;}if(min===null||d<min)min=d;}
const next=2n*W*L(BigInt(n+1),1n)+z, den=W*S;
return {arg,margin:String((next-max)*10n**12n/den),spread:String((max-min)*10n**12n/den)};
}
const v=verify();
if(v.arg!==219 || v.margin!=="1730631400" || v.spread!=="143511140") throw Error(JSON.stringify(v));
console.log(v);
```
