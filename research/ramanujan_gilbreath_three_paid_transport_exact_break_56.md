# Three paid outputs: optimal transport gain breaks exactly at check 57

The [three-payment transport certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/948a18c0669ebdecdb6a0a06a8f24dfc05c7f74c/abstract-concepts/pascal-report-distance-three-paid-exact-prefix-frontier.md) attains distance 6+r for up to 12 added checks on the 35-lane chart at prime 84,047. The same upper bound is attained for **every r through 56**, and it **fails at 57**, where the exact distance remains 62. This concerns independently delivered reports and arbitrary linear check functions, not missing raw inputs.

## Lower certificate: 55 decoded bucket reports plus one raw XOR

Keep the systematic raw reports. A check reporting a decoded bucket coordinate is linear in them, because the 35-lane inverse zeta transform is linear. The true bucket word is all ones, so a copy of coordinate i differs from a bad completion except when that bad word pays in bucket i. If coordinate i is reported W_i times, the number of misses against a bad word with paid support A is sum of W_i over A.

Use the 35-entry multiplicity list in the replay (total 55), followed by one XOR of raw lanes 252,253,254,255,508,509,510. Direct arithmetic on the same 631 bad supports gives distance 62 for the 56-check code. Deleting any 56−r surplus checks lowers distance by at most that many; the closest bad word in the raw transcript has distance 6, which caps distance by 6+r. Thus *every* subcollection of this multiset attains the ceiling for its size. The wide bucket checks are permitted, so this does not replace the lower-fan-in advantage of the 12-check plan.

## The ceiling obstruction is an odd dependence

Partition the 35 bucket addresses into the 16 pairs and three singletons printed in the replay. Their 19 bad words have bucketwise XOR equal to the genuine all-ones word. Since 19 is odd, the 19 **difference words** in raw coordinates have XOR zero. Every linear check therefore hits an even number of these competitors, at most 18, hence misses at least one. The sum of their raw distance excess above 6 is exactly 56. To attain 6+r, each competitor can miss at most its raw excess, so r≤56. More generally their average gives the upper bound
`floor((170+18r)/19)`
on distance at all r. For 57 this is 62, attained by adding any extra report to the 56-check certificate. The corresponding mixed fault condition is e+2f≤61 at either 56 or 57 added reports. The full distance curve after that remains open.

Append the following exact certificate checks to the linked 12-check replay. The 55 multiplicities and the dependence were found independently; the certificate itself needs no search or probabilistic assumption.

```js

const W=[3,2,4,5,1,1,3,1,1,2,3,0,1,1,3,0,3,1,1,1,1,1,3,1,2,1,0,1,1,1,0,3,1,1,1];
const check=[252,253,254,255,508,509,510].reduce((z,u)=>z^c(u),0n);
const patterns=[[]];
for(let i=0;i<n;i++){patterns.push([i]);for(let j=i+1;j<n;j++)patterns.push([i,j]);}
const D=Math.min(...patterns.map(A=>{const x=A.reduce((v,i)=>v^Z[i],T);return w(x)+55-A.reduce((s,i)=>s+W[i],0)+(w(x&check)&1);}));
if(W.reduce((a,b)=>a+b,0)!==55||D!==62)throw Error("lower "+D);
const cover=[[254,250],[168,184],[508,252],[170,186],[509,505],[40,56],[104,120],[248,504],[312,296],[510,506],[511],[106,122],[255,57],[185],[41,187],[313,253],[42,58],[249,251],[507]];
const X=cover.map(A=>A.reduce((x,u)=>x^Z[Q.indexOf(u)],T));
if(cover.flat().slice().sort((a,b)=>a-b).join()!==Q.join()||X.reduce((x,y)=>x^y,0n)||X.reduce((s,z)=>s+w(z)-6,0)!==56)throw Error("upper");
console.log({D,dependency:X.length,excess:56});

```
