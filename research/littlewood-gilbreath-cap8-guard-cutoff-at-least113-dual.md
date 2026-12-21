# The cap-eight adjacency wheel must reach at least 113

For the unique 57-half-gap shallow cap-eight word up to reflection, the least CRT guard cutoff was [bracketed by 101 and 127](https://github.com/eliottcassidy2000/math/blob/4c17e4b9cec734e1a037e7581ba59391e47e9027/research/hadamard-gilbreath-cap8-adjacency-guard-101-127.js). The lower bound is now **113**. In fact coverage through 109 fails even for the fractional relaxation. The proof is a short integer weighted-hole certificate with no phase-search assumptions.

For each prime a guard chooses at most one residue class, and the class must avoid all 58 marked half-offsets. The primes through 29 each have a unique legal class. Give all nine of these classes to the candidate automatically, since extra coverage cannot hurt; this leaves 44 skipped sites. Assign the following nonzero integer weights to those sites, assigning weight zero to the others:
```
2:6 12:7 15:7 21:2 26:3 32:7 35:6 36:5 42:6 50:4 56:7 57:5 63:6 66:6 77:2 78:4 80:7 86:3 102:6 108:1 110:2 123:4 155:4 168:5 180:4 200:1 201:2 206:7 212:2 222:1 242:3 245:3 248:2 287:3 288:6 291:5 297:6 302:3 305:3
```
The total demand is **166**. For each prime from 31 through 109, credit the most weight that *any* one of its legal classes covers. The resulting credits in prime order are
```
13 9 9 11 8 8 9 7 7 10 8 7 11 10 7 9 8 7 7
```
They sum to **165**. Overlap could only decrease that allowance. A putative cover would need 166, so 109 and every smaller cutoff are impossible. In the fractional model the available credits are still upper bounds because the total mass of classes bought per prime is at most one. The existing 127 upper witness survives; the remaining cutoffs are 113 and 127. This is a statement about a standalone CRT adjacency certificate, not an observed prime packet.

## Exact replay

```js
const w="566678787876654566765432345676654566787876654543323456787", A=[0];
for(const h of w)A.push(A.at(-1)+Number(h));
const H=Array.from({length:319},(_,i)=>i).filter(i=>!A.includes(i)), P=[];
for(let p=3;p<=109;p+=2)if(P.every(q=>p%q))P.push(p);
const R=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>A.every(a=>a%p!==r)));
const Z=H.filter(h=>!P.some((p,i)=>R[i].length===1&&h%p===R[i][0]));
const W=[[2,6],[12,7],[15,7],[21,2],[26,3],[32,7],[35,6],[36,5],[42,6],[50,4],[56,7],[57,5],[63,6],[66,6],[77,2],[78,4],[80,7],[86,3],[102,6],[108,1],[110,2],[123,4],[155,4],[168,5],[180,4],[200,1],[201,2],[206,7],[212,2],[222,1],[242,3],[245,3],[248,2],[287,3],[288,6],[291,5],[297,6],[302,3],[305,3]];
if(A.length!==58||H.length!==261||Z.length!==44||W.some(([h])=>!Z.includes(h)))throw Error("inventory");
const u=P.flatMap((p,i)=>R[i].length!==1?[Math.max(...R[i].map(r=>W.reduce((z,[h,v])=>z+(h%p===r?v:0),0)))]:[]);
if(W.reduce((s,[,a])=>s+a,0)!==166||u.reduce((s,a)=>s+a,0)!==165)throw Error("dual");
```
