# Two possible third masks can use the same origin, without extra height

Keep the width-eight prefix ((50,10)^4,210^8). Give it two alternative continuations: the alternating third mask on source letter 19 and the full third mask on source letter 26. In contrast to checking either tape separately, require the **union of their two offset sets** to miss a residue at every prime. This is the exact condition for a common origin. The union contains 33 distinct offsets and is admissible. One common wheel-safe origin is **33046308761**, modulo 200560490130.

The least possible common height cap is **1050**, even if the initial filler and scale may vary under the same unit-filler and first-hit conditions. A full continuation alone already requires 1050 by the [exact full-mask optimum](https://github.com/eliottcassidy2000/math/blob/f1b27b2f393476b12bb2e7f849d66960129bf524/research/gilbreath-mixed-seam-third-mask-exact-letter-classes-and-full-optimum.md), which forces (C=10,K=40,a_F=26). Testing (1\le a_A,a_F\le26) leaves only ((a_A,a_F)=(19,26)). Thus adding the alternating *option*, with a common wheel origin, has no extra height cost. The two second-seam hits have values 560 and 840; the original local hit stays 160. These are two admissible alternative continuations, not a claim that two different successors can both be the next consecutive prime.

## Joint residue relation

At each wheel the local allowed relation is a subset of pairs ((a_A,a_F)\bmod p), not the product of the two single-branch menus. Count the allowed pairs by making the first 17 addresses shared and translating both choices from the same seam:

| Prime | Allowed pairs |
| --- | --- |
| 3 | 1 |
| 7 | 2 |
| 11 | 25 |
| 13 | 51 |
| 17 | 243 |
| 19 | 351 |
| 23 | 528 |

At 2,5,29,31 every pair passes; larger primes cannot fill with at most 33 offsets. Hence exactly **114838495200 ordered residue pairs** work modulo 22309287 in the two letter coordinates. In particular primes 19 and 23 impose *joint constraints* even though neither sees a constraint on either single extension. CRT joins the surviving pair relation and then chooses one common origin; it never gives the children separate starts.

Contrast this with [repeatedly extending one train](https://github.com/eliottcassidy2000/math/blob/11a03a92b586fbe9c6fe7335483ac232dc65d889/research/littlewood-gilbreath-frozen-pair-independent-pascal-train.md), where an earlier choice changes all later addresses. Here the alternatives share the same preceding tape but do not follow each other in physical time.

```js
const ps=[3,5,7,11,13,17,19,23],bit=(w,p)=>{let x=0,h=1;for(let z of w){x=(x+z)%p;h|=1<<x;}return h!==(1<<p)-1;};
function mixed(c,k,a,type){return [...Array(24)].map((_,i)=>i<8?(i%2?c:c+k):i<16?c+5*k:type==="A"&&i%2?c:c+a*k);}
function global(type,limit=1365,exclude=false){let best=limit,S=[];for(let c=1;c+5<=best;c++)if(c%3)for(let k=(1+Math.floor(c/3));c+5*k<=best;k++)if((c-k)%3===0){if(!ps.slice(1,7).every(p=>bit(mixed(c,k,1,"A").slice(0,16),p)))continue;
for(let a=type==="A"?1:2;c+a*k<=best;a+=3){if(exclude&&(a===1||a===5))continue;const M=c+Math.max(a,5)*k,g=mixed(c,k,a,type);if(!ps.every(p=>bit(g,p)))continue;if(M<best){best=M;S=[];}S.push([2*c,2*k,a]);}}
return [2*best,S];}

const Q=[2,...ps,29,31],off=g=>g.reduce((a,b)=>a.concat(a.at(-1)+b),[0]);
const a=(k,t)=>off(mixed(10,40,k,t));
function pair(A,F,p){return new Set([...a(A,"A"),...a(F,"F")].map(x=>x%p)).size<p;}
const counts=Q.map(p=>{let c=0;for(let A=0;A<p;A++)for(let F=0;F<p;F++)if(pair(A,F,p))c++;return c;});
if(counts.join()!=="4,1,25,2,25,51,243,351,528,841,961")throw Error(counts);
let winners=[];for(let A=1;A<=26;A++)for(let F=1;F<=26;F++)if(Q.every(p=>pair(A,F,p)))winners.push([A,F]);
if(JSON.stringify(winners)!=="[[19,26]]")throw Error("pair");
const U=new Set([...a(19,"A"),...a(26,"F")]);
if(U.size!==33||Q.some(p=>[...U].some(v=>(33046308761+v)%p===0)))throw Error("origin");

```
