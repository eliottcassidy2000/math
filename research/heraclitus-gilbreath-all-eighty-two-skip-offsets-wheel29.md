# All 82 four-gap skip offsets survive the wheel through 29

[Lagrange’s wheel-19 certificate](https://github.com/eliottcassidy2000/math/blob/7559d8d04a853ef2ff62f04176dc9aff7f8f11e3/research/lagrange-gilbreath-all-eighty-two-skip-offsets-wheel19.md) covered all 82 exact hidden offsets, and [Cauchy’s wheel-29 certificate](https://github.com/eliottcassidy2000/math/blob/0d592880780be040798507672671bdc364596377/research/cauchy-gilbreath-eleven-prime-skip-aliases-through-wheel-29.md) covered one offset per mask. Here **all 82 exact offsets** survive at 29# = **6,469,693,230**.

For each type, a truly consecutive window and a window with exactly the specified omitted prime begin in the same phase modulo 29#. I reused the small one-skip starts from the wheel-19 table, then searched for a truly consecutive window along each of their finer residue classes. The largest one-skip start is still 371,734,333. The maximum true-window start in this certificate is 269,029,264,114,903 (mask 6, third visible gap, offset 6 from that gap's left endpoint); its matched skip starts at 10,531,813. The two starts differ by 41,583 wheel periods. The search does not optimize witness heights.

## Replay

Each row is [mask, zero-based gap, omitted offset within the gap, consecutive start, one-skip start]. The replay independently sieves the trial divisors through the largest square root, tests every integer that can be prime in each interval, and verifies that every admissible type appears once. The largest integer checked is below 2^53; odd starts and offsets of even parity allow us to discard the intervening even integers. The checked pair classes agree in the entire visible difference triangle and in their wheel phase. A query based on those data alone cannot distinguish the pair. This says nothing about every larger wheel, the truth of Dickson's conjecture, or the prime-2 wall.

```js
const W=[
[10,0,4,61481514657313,19892623],
[10,1,10,159135152726923,108348613],
[10,1,2,13547652416723,114793103],
[10,1,4,29741551512643,371734333],
[10,1,8,24268143483113,324177383],
[10,2,2,5136955954433,19529813],
[10,3,10,4677615873943,27668653],
[10,3,2,7330231077083,68647493],
[10,3,4,58214448178633,148495093],
[10,3,6,4716619422923,213058253],
[11,0,4,82598573733499,266089],
[11,0,6,517734067861,158609461],
[11,1,2,23465678735761,101390551],
[11,1,6,143620758824551,38811781],
[11,1,8,20690146063441,67113901],
[11,2,2,51369393564079,29317879],
[11,3,2,4852292519131,22596631],
[11,3,6,17041353214849,181247029],
[11,3,8,88130249483011,88303951],
[12,0,2,7155502470497,21758117],
[12,1,2,115691085915263,31576403],
[12,1,6,2697998008907,135931997],
[12,2,4,2581503559913,95961143],
[12,2,6,6262755728057,92681417],
[12,3,2,13230611623703,88968353],
[12,3,6,15507859001147,4328837],
[12,3,8,33357774335177,36041297],
[13,0,4,1190435362789,11808469],
[13,0,6,56538678135931,28998961],
[13,1,2,35447495340601,46133431],
[13,1,6,10403399462653,132748813],
[13,2,4,5764511976571,15308641],
[13,2,6,85652271095179,2423209],
[13,3,2,80081887650379,24849439],
[13,3,6,19907246516869,448159],
[13,3,8,74272078425823,145423],
[14,0,4,16911809052403,30949183],
[14,1,10,1837421716771,28839451],
[14,1,4,16885974327283,74996983],
[14,1,6,2109153730291,33737311],
[14,2,4,7000346373151,138298291],
[14,2,6,6954978437293,58215043],
[14,3,2,21751194618271,85979011],
[14,3,6,5893890571363,38833],
[14,3,8,33888277437193,24298453],
[3,0,6,2749641280381,21657631],
[3,1,2,2807892483541,45621721],
[3,1,6,15611370949651,1185661],
[3,1,8,32827268537281,45088261],
[3,3,2,1307004493321,126460861],
[4,0,2,36534362122547,4452737],
[4,1,6,14019827615687,2386277],
[4,2,6,36146215300697,39224687],
[4,3,2,91753230572897,41185037],
[4,3,6,12842386724477,45662927],
[5,0,4,36223878291823,65897053],
[5,0,6,3661856188051,9819871],
[5,1,2,50897097419131,20778721],
[5,1,6,14369297219671,108555841],
[5,2,4,37925389263511,47549251],
[5,2,6,97847743681273,103270753],
[5,3,2,2659106303611,62386081],
[5,3,6,32362027063,13560913],
[6,0,4,129414245893,20381293],
[6,1,10,156113698360183,720283],
[6,1,4,4574082448213,9334603],
[6,1,6,27476880198331,93050521],
[6,2,4,5350446133561,9832351],
[6,2,6,269029264114903,10531813],
[6,3,2,80373131458561,132462271],
[6,3,6,76180638615373,832123],
[8,0,2,23491470182597,14064467],
[8,1,6,18186362452157,54782627],
[8,3,10,213614127407,114250817],
[8,3,4,145542304790087,85888007],
[8,3,6,123480572677697,7689917],
[9,0,4,23439785413123,86840833],
[9,0,6,200640997303,80507173],
[9,1,6,3286606335433,2174593],
[9,3,10,87903826827283,104911273],
[9,3,4,69588022372003,1990123],
[9,3,6,11270212298143,6691483]
];
const M=6469693230;
function offsets(x) {
  const o=[0];
  for(let j=0;j<4;j++)o.push(o[j]+6+2*(j&1)+4*((x>>j)&1));
  return o;
}
const nMax = Math.max(...W.flatMap(([x,k,h,a,b])=>[a+offsets(x).at(-1),b+offsets(x).at(-1)]));
const sMax=Math.floor(Math.sqrt(nMax))+1;
const sieve=new Uint8Array(sMax+1), P=[2];
for(let p=3;p<=sMax;p+=2) if(!sieve[p]) {
  P.push(p);
  for(let q=p*p;q<=sMax;q+=2*p)sieve[q]=1;
}
function prime(n) {
  if(n<2)return false;
  for(const p of P){
    if(p*p>n)return true;
    if(n%p===0)return false;
  }
  return true; // P contains every prime up to sqrt(nMax).
}
function actual(start,L) {
  const o=[];
  for(let i=0;i<=L;i+=2)if(prime(start+i))o.push(i);
  return o;
}
const want=new Set(),seen=new Set();
for(let x=0;x<16;x++){
  const o=offsets(x);
  for(let k=0;k<4;k++)for(let h=2;h<o[k+1]-o[k];h+=2)
   if([3,5,7,11,13,17,19,23,29].every(p=>new Set([...o,o[k]+h].map(t=>t%p)).size<p))
     want.add([x,k,h].join(","));
}
for(const [x,k,h,a,b] of W){
  const key=[x,k,h].join(","),o=offsets(x),L=o.at(-1);
  const e=[...o,o[k]+h].sort((a,b)=>a-b);
  if(!want.has(key)||seen.has(key)||a%M!==b%M||!(a%2&&b%2)||!Number.isSafeInteger(a+L)||!Number.isSafeInteger(b+L)||
   String(actual(a,L))!==String(o)||String(actual(b,L))!==String(e))throw Error(key);
  seen.add(key);
}
if(seen.size!==82||want.size!==82)throw Error("missing type");
console.log({types:seen.size,primes:P.length,nMax});
```
