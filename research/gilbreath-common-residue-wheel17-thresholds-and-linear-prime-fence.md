# Common absolute-difference residues through prime 17

Extend the [cap computation through 13](https://github.com/eliottcassidy2000/math/blob/21b5e1d9a26f183c8f609f2ca69f3851eeabc104/research/gilbreath-common-residue-wheel-gap-caps-and-cycle-thresholds.md) to W=255255, the product of 3,5,7,11,13,17. A candidate tape has positive half-gaps h≤B, all points coprime to W, and each absolute difference of successive half-gaps congruent to a fixed c mod 3.

| c | First cap with indefinite length | Exact maximum vertices one below | A cycle at first cap: states | Cycle start modulo W |
|---|---:|---:|---:|---:|
| 0 | 21 | 6077 | 46080 | 1 |
| 1 | 13 | 5392 | 54885 | 1 |
| 2 | 14 | 7711 | 41553 | 103 |

Each displayed cycle has exact integer displacement 2W in the point coordinate, the smallest possible positive displacement for a return: it must be a multiple of W and is even. The cycles are not claimed shortest by number of states. The length bounds count *candidate vertices*, not verified prime runs. For actual primes above 17 they are necessary obstructions for the stated capped branches. They are not a variable-cap bound or a result on Gilbreath's full conjecture.

The state deletion replay retains only (x,g) for which both x and x−2g are units. Every legal directed transition stays in that set. Reverse deletion from sinks stores the longest continuation when the graph is acyclic; undeleted states guarantee a cycle. A stored outdegree counts exactly the successors still present. The code below independently reproduces the three predecessor bounds through 13 as well.

## A linear obstruction in the wheel's last prime

There is a stronger elementary asymptotic fence than the wheel-average bound W/φ(W). Let y be the largest prime in a full odd wheel W (containing every odd prime up to y). In the half-step coordinate n, use the affine chart x=1+2n modulo W. The consecutive coordinates n=1,...,(y−1)/2 are all forbidden: their x-labels run over odd integers 3,5,...,y, each with an odd prime divisor in W. Thus an indefinitely increasing wheel tape in *any* branch needs half-gap cap B≥(y+1)/2 to cross that interval, regardless of its marks or starting residue. For the zero branch one can instead use the older exact 3J(V) formula. This is a linear wheel fence, not a Cramér-scale theorem about actual consecutive primes.

This uses the same marked-position principle as the [alternating exact unit-gap family](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md): passing every fixed wheel at growing span is compatible with failure at a fixed cap once the wheel is large enough.

## Replay (JavaScript)

```js
function run(p,B,c){
const W=p.reduce((a,b)=>a*b,1),ok=new Uint8Array(W).fill(1);for(const t of p)for(let x=0;x<W;x+=t)ok[x]=0;
const A=[], ix=new Int32Array(W).fill(-1);for(let x=0;x<W;x++)if(ok[x]){ix[x]=A.length;A.push(x);}
const S=A.length*B, deg=new Uint8Array(S),dp=new Uint32Array(S),q=new Uint32Array(S),full=new Uint8Array(S);
const opts=Array.from({length:B},(_,i)=>Array.from({length:B},(_,j)=>j).filter(j=>Math.abs(i-j)%3===c));
let tail=0,all=0,best=1;
for(let i=0;i<A.length;i++){let x=A[i];for(let g=0;g<B;g++){const z=i*B+g;if(!ok[(x-2*(g+1)+W)%W])continue;full[z]=1;all++;let d=0;for(const h of opts[g])if(ok[(x+2*(h+1))%W])d++;deg[z]=d;if(!d)q[tail++]=z;}}
let hd=0;
while(hd<tail){let z=q[hd++],g=z%B,i=(z-g)/B,x=(A[i]-2*(g+1)+W)%W;best=Math.max(best,dp[z]+2);
for(const b of opts[g]){let z0=ix[x]*B+b;if(full[z0]){dp[z0]=Math.max(dp[z0],dp[z]+1);if(--deg[z0]===0)q[tail++]=z0;}}}
if(hd===all)return {best,all};
const seen=new Int32Array(S).fill(-1),path=[];let z=deg.findIndex(x=>x>0);
while(seen[z]<0){seen[z]=path.length;path.push(z);const g=z%B,i=(z-g)/B;for(const b of opts[g]){let y=ix[(A[i]+2*(b+1))%W];if(y>=0&&deg[y*B+b]){z=y*B+b;break;}}}
let cyc=path.slice(seen[z]);return {cycle:cyc.length,start:A[Math.floor(cyc[0]/B)],winding:2*cyc.reduce((a,b)=>a+b%B+1,0)/W,all};}
const P13=[3,5,7,11,13], P17=[...P13,17];
for (const [P, caps, bounds, sizes] of [
  [P13,[15,11,13],[582,1460,1797],[2880,3584,2606]],
  [P17,[21,13,14],[6077,5392,7711],[46080,54885,41553]]
]) for(let c=0;c<3;c++){
  const lo=run(P,caps[c]-1,c), hi=run(P,caps[c],c);
  if(lo.best!==bounds[c]||hi.cycle!==sizes[c]||hi.winding!==2)throw Error("check failed");
  console.log({p:P.at(-1),c,cap:caps[c],lo,hi});
}
```
