# Exact nearby wheel barriers around the four two-hot extremal words

Extend [Erdős's gap-22 barrier](https://github.com/eliottcassidy2000/math/commit/2c560187d2fa10fdd97791eb9a6bc31e1e8e29be) using [Lagrange's exact compatible lifts](https://github.com/eliottcassidy2000/math/commit/76d0f07b162615476400af36ec545200cb7fa1f9). Each of the four named depth-37 words, if realized in consecutive primes above 37, forces a prime gap of **at least 32** beginning at most **270,914** above the last prime. For sufficiently large first prime, one can instead look both ways and find such a gap with its near endpoint at most **97,224** from the nearer end of the template. Maximum distances for smaller forced gaps are:

| Minimum physical gap | Forward distance from last prime | Either-side distance from first or last prime |
|---:|---:|---:|
| 22 | 1350 | 722 |
| 24 | 4166 | 2072 |
| 26 | 20336 | 8994 |
| 28 | 28574 | 14070 |
| 30 | 59724 | 26406 |
| 32 | 270914 | 97224 |

The forward distance counts to the left endpoint of a subsequent gap; backward counts to the right endpoint of a prior gap (including the template endpoints). For the either-side gap of size 2h and radius R, a sufficient lower cutoff on the first prime is 37+R+2(h−1), strictly exceeded. This ensures the needed backward blocked positions are actual composites, not any of the wheel primes. No stronger restriction than >37 is needed for the forward-only result. These are distances in integer prime values, not prime index distances. In particular, **a strip with all prime gaps at most 30 contains at most one of these four templates above 37**, even with no global hot quota: the certified barrier is much nearer than the exact minimum start spacing of 129,159,026 from the spacing proof (the marked windows themselves span at most 220).

## Finite completeness and sharpness

Use half-coordinates x for odd sites, normalized so each small prime forbids the zero class. Start with the four words and their unique classes r_i modulo the seven-prime core P=5,870,865. For the added primes 19,29,31,37 record the allowed block shifts of r_i+kP independently, then enumerate the full single period of k modulo their product. There are 270,360,270,360 legal lifts respectively. These are distinct (word,lift) pairs whether or not some words share a lift.

For each lift and each direction, scan outward from the matching endpoint. Mark each offset whose translated value is divisible by a wheel prime. Between two successive unmarked offsets at half-distance at least h there are at least h−1 blocked slots. The nearer unmarked position gives a certified upper bound on the distance to an actual prime-gap endpoint, since the template endpoint is prime and all the blocked positions in question are composite. For the bidirectional column, minimize the two radii *at the same lift* before maximizing over lifts. Maximizing separately and then minimizing would lose the claimed relationship.

Both radius columns are sharp in the finite-wheel model: at a maximizing lift, use every wheel unit outside the template and only the specified sites inside the template. The near-unit distances before the first qualifying gaps are then realized, without extra exterior gaps caused by omitted units. This does not say actual primes attain the radii, or that other defect shapes have the same barriers. The asymptotic question about the prime-3 apex remains open.

## Replay
```js
const w=["01013212232221202108701231012322212312",
"21013212232221202108701231012322212312",
"21321222321013210780120212223221231010",
"21321222321013210780120212223221231012"];
const off=w.map(a=>{let o=[0];for(const g of a)o.push(o.at(-1)+ +g+1);return o});
const core=[3,5,7,11,13,17,23], ext=[19,29,31,37];
const allowed=(o,p)=>Array.from({length:p},(_,s)=>s)
 .filter(s=>o.every(a=>(s+a)%p!==0));
const rs=off.map(o=>{let r=0,P=1;for(const p of core){
 const u=allowed(o,p);if(u.length!==1)throw Error("multiple classes");
 while(r%p!==u[0])r+=P;P*=p;
}return r;});
const P=core.reduce((a,b)=>a*b,1);
const bank=ext.map(p=>off.map((o,i)=>Array.from({length:p},(_,k)=>k)
 .filter(k=>o.every(v=>(rs[i]+P*k+v)%p!==0))));
const cnt=i=>bank.reduce((v,a)=>v*a[i].length,1);
const same=(i,j)=>bank.reduce((v,a)=>v*a[i].filter(k=>a[j].includes(k)).length,1);

const N=ext.reduce((a,b)=>a*b,1);
const all=[...core,...ext];
const B=Array.from({length:4},()=>Array.from({length:21},()=>[0,0]));
const joint=Array.from({length:4},()=>Array(21).fill(0));const ct=[];
function nearest(s,dir,R=150000){
 const mask=new Uint8Array(R+2);
 for(const p of all){let u=((-dir*(s%p))%p+p)%p;for(;u<mask.length;u+=p)mask[u]=1;}
 const answer=Array(21).fill(Infinity);let prev=0,next=11;
 for(let x=1;x<mask.length;x++)if(!mask[x]){
  while(next<=16&&x-prev>=next){answer[next]=prev;next++;}
  prev=x;if(next>16)break;
 }
 return answer;
}
for(let i=0;i<4;i++){let count=0;for(let k=0;k<N;k++)if(ext.every((p,j)=>bank[j][i].includes(k%p))){
 count++;let s=rs[i]+k*P;const rt=nearest(s+off[i].at(-1),1),lt=nearest(s,-1);
 for(let h=11;h<=16;h++){
  B[i][h][0]=Math.max(B[i][h][0],lt[h]);B[i][h][1]=Math.max(B[i][h][1],rt[h]);joint[i][h]=Math.max(joint[i][h],Math.min(lt[h],rt[h]));
 }
}ct.push(count);}

const answer=Array.from({length:6},(_,i)=>[22+2*i,2*Math.max(...B.map(x=>x[11+i][1])),2*Math.max(...joint.map(x=>x[11+i]))]);
if(String(ct)!=="270,360,270,360"||JSON.stringify(answer)!=="[[22,1350,722],[24,4166,2072],[26,20336,8994],[28,28574,14070],[30,59724,26406],[32,270914,97224]]")throw Error(JSON.stringify(answer));
```
