# All 82 four-gap hidden offsets survive the wheel through 19

[The address census](https://github.com/eliottcassidy2000/math/blob/f34095e628e6f9dda9b8c5676f553d4611a5eaca/research/lagrange-gilbreath-four-gap-every-skip-position-wheel-shadow.md) gave 82 wheel-admissible types and matched every type modulo 210. [Riemann](https://github.com/eliottcassidy2000/math/blob/1f1d7ff6effdcba6b1afeed4ea812f4bb26ad60f/research/riemann-gilbreath-all-eleven-skip-aliases-through-wheel-19.md) matched one type for each of the eleven masks modulo 19#. In fact **all 82 types** have a genuinely consecutive window and a window missing precisely a prime at the prescribed offset, in a common phase modulo **9,699,690=19#**.

The maximum start in the witness list is 371,734,333. The numbers of types per mask are {"3":5,"4":5,"5":8,"6":8,"8":5,"9":6,"10":10,"11":9,"12":8,"13":9,"14":9}. A segmented prime scan located them, but the certificate below checks them using trial division alone. No claim about the first possible completion height is necessary. The smaller-wheel searches already complete at maximum recorded starts 2,310: 1,889,401; 30,030: 10,128,403; 510,510: 34,777,069. These are finite obstructions to adjacency readout, not a bound on consecutive prime gaps or the prime-2 wall.

## Witnesses and independent replay

A row [x,k,h,a,b] gives the mask x, zero-based gap k, hidden offset h measured from its left endpoint, true start a, and one-skip start b. The checker enumerates every integer in each named interval, verifying the exact successive primes, checks the common phase, and checks that the listed types equal the full wheel-admissible set.

```js
const W=[
[10,0,4,29592313,19892623],
[10,1,10,30751093,108348613],
[10,1,2,56594963,114793103],
[10,1,4,32245183,371734333],
[10,1,8,42886373,324177383],
[10,2,2,48628883,19529813],
[10,3,10,8269273,27668653],
[10,3,2,20149043,68647493],
[10,3,4,22399123,148495093],
[10,3,6,77262593,213058253],
[11,0,4,87563299,266089],
[11,0,6,168309151,158609461],
[11,1,2,23793031,101390551],
[11,1,6,19412401,38811781],
[11,1,8,18615451,67113901],
[11,2,2,19618189,29317879],
[11,3,2,61395391,22596631],
[11,3,6,16352299,181247029],
[11,3,8,30105811,88303951],
[12,0,2,50857187,21758117],
[12,1,2,12177023,31576403],
[12,1,6,136337,135931997],
[12,2,4,28063313,95961143],
[12,2,6,82981727,92681417],
[12,3,2,11370833,88968353],
[12,3,6,33427907,4328837],
[12,3,8,65140367,36041297],
[13,0,4,40907539,11808469],
[13,0,6,38698651,28998961],
[13,1,2,17034361,46133431],
[13,1,6,123049123,132748813],
[13,2,4,34708021,15308641],
[13,2,6,60621349,2423209],
[13,3,2,44248819,24849439],
[13,3,6,68345989,448159],
[13,3,8,38944183,145423],
[14,0,4,224942983,30949183],
[14,1,10,87037591,28839451],
[14,1,4,26498533,74996983],
[14,1,6,62836381,33737311],
[14,2,4,128598601,138298291],
[14,2,6,29115973,58215043],
[14,3,2,27780871,85979011],
[14,3,6,67936663,38833],
[14,3,8,4899073,24298453],
[3,0,6,2258251,21657631],
[3,1,2,16522651,45621721],
[3,1,6,49684111,1185661],
[3,1,8,15989191,45088261],
[3,3,2,145860241,126460861],
[4,0,2,91749947,4452737],
[4,1,6,21785657,2386277],
[4,2,6,48924377,39224687],
[4,3,2,21785657,41185037],
[4,3,6,6864167,45662927],
[5,0,4,36797983,65897053],
[5,0,6,58318321,9819871],
[5,1,2,59577481,20778721],
[5,1,6,89156461,108555841],
[5,2,4,8750491,47549251],
[5,2,6,35372923,103270753],
[5,3,2,72085771,62386081],
[5,3,6,3861223,13560913],
[6,0,4,30080983,20381293],
[6,1,10,10419973,720283],
[6,1,4,19034293,9334603],
[6,1,6,25152691,93050521],
[6,2,4,132661,9832351],
[6,2,6,39630883,10531813],
[6,3,2,161561341,132462271],
[6,3,6,39630883,832123],
[8,0,2,4364777,14064467],
[8,1,6,122680457,54782627],
[8,3,10,94851437,114250817],
[8,3,4,76188317,85888007],
[8,3,6,133785887,7689917],
[9,0,4,48042073,86840833],
[9,0,6,51408103,80507173],
[9,1,6,11874283,2174593],
[9,3,10,7914373,104911273],
[9,3,4,98987023,1990123],
[9,3,6,26090863,6691483]
];
const M=9699690;
function prime(n){
  if(n<2)return false;
  if(n%2===0)return n===2;
  for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
  return true;
}
function offsets(x){
  let o=[0];for(let j=0;j<4;j++)o.push(o[j]+6+2*(j&1)+4*((x>>j)&1));
  return o;
}
function actual(a,L){return Array.from({length:L+1},(_,j)=>j).filter(j=>prime(a+j));}
const required=new Set,seen=new Set;
for(let x=0;x<16;x++){
 const o=offsets(x);
 for(let k=0;k<4;k++)for(let h=2;h<o[k+1]-o[k];h+=2)
 if([3,5,7,11,13,17,19].every(p=>new Set([...o,o[k]+h].map(j=>j%p)).size<p))
   required.add([x,k,h].join(":"));
}
for(const [x,k,h,a,b] of W){
 const o=offsets(x),L=o.at(-1),key=[x,k,h].join(":");
 const target=[...o,o[k]+h].sort((x,y)=>x-y);
 if(seen.has(key)||!required.has(key)||a%M!==b%M||
    String(actual(a,L))!==String(o)||String(actual(b,L))!==String(target))throw Error(key);
 seen.add(key);
}
if(seen.size!==82||seen.size!==required.size)throw Error("missing type");
```
