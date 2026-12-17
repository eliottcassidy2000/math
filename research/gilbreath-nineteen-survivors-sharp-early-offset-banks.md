# Sharp terminal-primality banks for 19 marked Gilbreath sieve survivors

Take the seven one-free-gap survivors (start ≤10^17) and six two-free-gap survivors (start ≤10^16) from [Ramanujan's five-core sieves](https://github.com/eliottcassidy2000/math/blob/7ac003023a3425889c95d08a5c4eb23afa48d028/research/ramanujan-gilbreath-five-two-free-tail-cores-through-1e16.md), and the six translated 105-clock survivors (start ≤10^15) from [Euler's three-core sieve](https://github.com/eliottcassidy2000/math/blob/cd8208b4d1a8a1197d23531ea1212c8a68fe2735/research/gilbreath-105-clock-hulls-to-1300-excluded-to-10e15.md). This is an audit **after those sieves**, not a replacement for their small-prime constraints. A row is a marked (core, integer start) pair. A physical offset can reject the row only if it is wanted in that row and the corresponding integer is composite.

| Question, one fixed bank across all 19 rows | Sharp result |
|---|---|
| Fewest reads, no offset deadline | Two, uniquely {6,14} |
| Earliest physical deadline | 6, requiring all of {0,2,6} |
| Preserve each row's exact first wanted composite | {0,2,6}, with an increasing scan |
| Survive any one erased read, no deadline | Four; exactly {0,2,6,14}, {6,14,66,584}, {6,14,66,734} |
| Survive an erasure with the earliest possible deadline | 14; uniquely {0,2,6,14} |

Ramanujan independently found the {2,6} fast audit for the first 13 rows. It does not transfer to the translated 105-clock rows: start 204912706487477 in the shift-750 core has prime wanted sites at offsets 2 and 6, and composite at offsets 0 and 14. Conversely, {6,14} determines the final verdict without recovering that earliest failure. The one-erasure result means deleting an arbitrary physical sensor from the fixed bank, without a replacement or a repeated read; it does not allow adversarial flips.

For each offset form its mask of rows with a wanted composite there. There are 68 nonempty masks indexed by physical offsets (equal masks are kept if the offsets differ). Their union is the output for a clean bank, and the at-least-two union is the output for one erasure. To enumerate, append a fresh mask x to a pair (A,B) of sets with at least one and at least two marks: the update is (A OR x, B OR (A AND x)). The earliest deadlines also follow directly from the per-row first and second composite columns. Nontrivial exact divisors are included for those 38 marks. Other entries and the minimality checks use [Sinclair's deterministic 64-bit strong probable-prime bank](https://www.miller-rabin.appspot.com/); all integers tested are below 2^64. The replay checks the offset compression given the cited sieve outputs; it does not rerun the enclosing sieves.

### Atlas and historical transfers

- [Addresses versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) and [fixed deletion masks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-four-point-optimal-deletion-queries.md) suggest optimizing fixed physical reads while keeping the ordered first-hit record separate. The prime-2 fold is **not** this sieve read: its first failure is a lateral integer driver, and a [later exact row can hide it on prime-valued, nonconsecutive tapes](https://github.com/eliottcassidy2000/math/blob/8e1bbd23e72df11defb53d13f0581d8ebe3973bf/research/gilbreath-anchored-three-prime-tail-first-hit-and-exact-row-rejoin.md).
- **March, [the cyclic five-tournament orbit](https://github.com/eliottcassidy2000/math/commit/ad21b2d13b10a215d0b1c8ff6a39dd76a048fe14):** unlabeled orbit size is safe as a count, but quotienting interchangeable-looking sensors would spoil erasure counts. Two different physical offsets may have the same mask and still provide two independent erasure positions.
- **June, [Vieta aliquot carriers](https://github.com/eliottcassidy2000/math/commit/8f7e73b7589c84362992545318c6defb6c48db57):** retain oriented factor witnesses, not just a height. Here the witnesses are exact divisors at named integer lifts, not reusable once a start changes.
- **October, [anchored Collatz debt and chirotopes](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f):** run transparency needs a stable anchor. Here 105-clock congruence does not preserve the physical composite mark after translation, so both physical placements must stay in the audit.

### Standalone terminal-audit replay

```js
const offsets={"one:0":[0,2,6,14,30,62,66,74,90,212,216,224,240,480,482,486,494,510,632,636,644,660,692,696,704,720],"one:1":[0,2,6,14,30,152,156,164,180,212,216,224,240,510,512,516,524,540,572,576,584,600,722,726,734,750],"two:0":[0,2,6,14,30,62,66,74,90,212,216,224,480,482,486,494,510,632,636,644,660,692,696,704],"two:1":[0,2,6,14,30,152,156,164,180,212,216,224,510,512,516,524,540,572,576,584,600,722,726,734],"clock:0":[0,2,6,14,30,50,66,86,102,336,356,372,392,750,752,756,764,780,800,816,1050,1070,1086,1106,1122,1142],"clock:1":[0,2,6,14,30,50,66,300,320,336,356,372,392,510,512,516,524,540,560,576,596,612,846,866,882,902]};
const certificates=[
["one",0,"27215125354783277",[0,"351437"],[2,"3617"]],
["one",1,"10978028437088807",[0,"24967"],[2,"24103"]],
["one",1,"82523573008349567",[2,"7369"],[6,"11369"]],
["one",1,"28367362000050167",[6,"327350033"],[14,"23063"]],
["one",1,"53608424047161077",[2,"53932057"],[14,"151423"]],
["one",1,"17797793033203277",[0,"6907"],[2,"30476221"]],
["one",1,"34696041785718407",[0,"68690669"],[6,"71471"]],
["two",0,"5020605878153777",[2,"9958681"],[6,"41269147"]],
["two",1,"2641277331355757",[2,"76543"],[6,"29916919"]],
["two",1,"2535676883592947",[2,"3982877"],[6,"719683"]],
["two",1,"8617307625469637",[0,"88177"],[2,"9053153"]],
["two",1,"6812667219180917",[0,"6840061"],[2,"4086487"]],
["two",1,"9963344029371827",[2,"5073967"],[6,"5737"]],
["clock",0,"204912706487477",[0,"568577"],[14,"25153061"]],
["clock",0,"923496205560917",[2,"318407"],[6,"5699599"]],
["clock",1,"987840390966677",[0,"794887"],[2,"1087"]],
["clock",1,"741905436271247",[2,"3517"],[6,"3878113"]],
["clock",1,"393393556645337",[0,"3877"],[6,"130349"]],
["clock",1,"101219187692717",[0,"666749"],[6,"47407"]]
];
const cases=certificates.map(([k,i,n])=>({k,i,n,a:offsets[k+":"+i]}));
function power(a,k,n){let t=1n;for(;k;k>>=1n,a=a*a%n)if(k&1n)t=t*a%n;return t;}
function prime(n){if(n<2n)return false;if(n>=2n**64n)throw Error("bound");if(n%2n===0n)return n===2n;let d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}outer:for(let a of [2n,325n,9375n,28178n,450775n,9780504n,1795265022n]){a%=n;if(!a)continue;let x=power(a,d,n);if(x===1n||x===n-1n)continue;for(let i=1;i<s;i++){x=x*x%n;if(x===n-1n)continue outer;}return false;}return true;}
function fail(rows){return rows.map(({a,n,...r})=>({...r,n,kill:a.filter(t=>!prime(BigInt(n)+BigInt(t)))}));}

const K=fail(cases), C=[...new Set(K.flatMap(r=>r.kill))].sort((a,b)=>a-b);
for(let i=0;i<K.length;i++){
 const r=K[i], cert=certificates[i].slice(3);
 if(cert.map(p=>p[0]).join()!==r.kill.slice(0,2).join())throw Error("first hits");
 for(const [t,ds] of cert){
  const d=BigInt(ds), a=BigInt(r.n)+BigInt(t);
  if(d<=1n||d>=a||a%d)throw Error("factor");
 }
}
const M=C.map(x=>K.reduce((m,r,i)=>m|(r.kill.includes(x)?1<<i:0),0)), O=(1<<K.length)-1;
function search(size,max,hits){
 const out=[];
 function go(i,L,A,B,S){
  if(!L){if((hits===1?A:B)===O)out.push(S);return;}
  for(let j=i;j<C.length&&C[j]<=max;j++)go(j+1,L-1,A|M[j],B|(A&M[j]),S.concat(C[j]));
 }
 go(0,size,0,0,[]);return out;
}
const check=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify(a));};
check(C.length,68);
check(Math.max(...K.map(r=>r.kill[0])),6);
check(Math.max(...K.map(r=>r.kill[1])),14);
check(search(1,Infinity,1),[]);
check(search(2,Infinity,1),[[6,14]]);
check(search(2,6,1),[]);
check(search(3,6,1),[[0,2,6]]);
check(search(3,Infinity,2),[]);
check(search(4,Infinity,2),[[0,2,6,14],[6,14,66,584],[6,14,66,734]]);
```

The result is an exact finite post-sieve query optimization for three named cohorts. It neither excludes other starts nor proves any infinite prime-2 wall bound.
