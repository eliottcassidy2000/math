# One more prime kills the first surviving aperture rail

For the [37-fixture’s two signed continuation moves](https://github.com/eliottcassidy2000/math/blob/9343736012b5a414ca7e3fa1fe4a72d3610ccedc/research/gilbreath-prime-skip-two-rail-quadratic-aperture.md), keep \((q,a)\to(q+2b,b)\) with \(b=a\pm1>0\). A prime-style wheel means every label is coprime to the chosen product of odd primes. The height cap is \(a\le A\).

**Exact result.** With odd primes through 17, cap 48 kills every infinite wheel path and cap 49 admits one reachable from \((37,4)\). A concrete reduced cycle has 10,730 moves; the lifted integer label advances by 510,510 per return, not zero. Adding **only 19** kills every infinite wheel path even at cap **51**. At that cap all paths of prime labels above 19 have at most **789 moves**. That last upper bound is not claimed sharp. The 43-move actual-prime computation from 37 is separate; the wheel theorem is uniform in the starting label and amplitude.

| Largest sieving prime | First cap allowing an infinite wheel path | Exact maximum moves at cap one lower |
|---|---:|---:|
| 3 | 2 | 0 |
| 5 | 4 | 7 |
| 7 | 11 | 45 |
| 11 | 13 | 143 |
| 13 | 28 | 801 |
| 17 | 49 | 6447 |
| 19 | at least 52 | at most 789 at 51 |

## Why the selective lift suffices

Use states \((q\bmod W,a)\), retaining only unit residues. Repeatedly remove states with no outgoing edge. In the finite graph, the leftover states are exactly the ones that can reach a directed cycle. On the removed part, a sink-first pass returns the exact longest remaining path. At cap 51 the 17-wheel leaves 440,068 states; its removed states have longest path 294.

Any cycle after adding 19 must project entirely into the old infinite-path set. Attach a mod-19 coordinate **only there**, updating it by \(2b\) and excluding zero. This selective lift has no cycle and longest path 494. A path may leave that lifted set once, but cannot come back: an old discarded state with an edge back into the old set would not have been discarded. Thus at most \(494+1+294=789\) moves. For a fixed target state, a predecessor at each candidate neighboring height is unique because the translation \(q\mapsto q+2b\) is invertible; this justifies the two stored reverse slots in the exact replay.

The [mod-3 Motzkin factorization](https://github.com/eliottcassidy2000/math/blob/ecdf3857c58bec30c4af1eb608643f13cc1de5c4/research/weil-gilbreath-quadratic-aperture-mod3-motzkin-excursions.md) counts returns around named heights. The [selective residue lift on the Collatz side](https://github.com/eliottcassidy2000/math/blob/b1fd6f94e202e644ef8828f900cf3aa2233ec714/research/collatz-selective-lift-seven-state-exact-two-price-optima.md) suggests not refining states once a coarser certificate already rules out recurrence. Here the partition is the old sink-pruned set versus its discarded complement, so no probabilistic assumption enters.

## What no fixed wheel can prove

At every odd modulus \(W>1\), choose \(a=(W-1)/2\), \(q\equiv1\bmod W\) and alternate \(+,-\). The two steps increase \(q\) by \(W+1\) and \(W-1\); labels alternate residues 1 and 2, both units. So no fixed odd wheel kills this model when amplitude is unrestricted. In the opposite direction, for any fixed cap \(A\) one can choose \(A\) distinct odd primes and use CRT to force a block of \(A\) consecutive *half-coordinate* sites \(u=(q-1)/2\) with \(2u+1\) composite once large enough. Such blocks recur periodically and steps at most \(A\) cannot cross them. Hence any hypothetical infinite actual-prime continuation must use unbounded amplitude. This is the exact bounded-gap barrier here, not a proof about consecutive-prime Gilbreath arrays.

## Replay (JavaScript)

```js
function wheel(W,A,q0=37,a0=4,mode="seed"){
const ok=new Uint8Array(W).fill(1);for(let p=3;p<=W;p+=2)if(W%p===0&&ok[p%W])for(let j=0;j<W;j+=p)ok[j]=0;
const L=(A+1)*W;
if(mode==="seed"){
 const color=new Uint8Array(L), queue=[[q0%W,a0,0,0]],end=[];
 if(a0>A||!ok[q0%W])return {n:0,loop:false};
 let depth=0;nloop:while(queue.length){let x=queue.at(-1),[q,a,d,j]=x,i=a*W+q; if(!j){color[i]=1;depth=Math.max(d,depth);} if(j>=2){color[i]=2;queue.pop();continue;}x[3]++;
 let b=a+(j===0?-1:1);if(b<1||b>A)continue;let v=(q+2*b)%W,z=b*W+v;if(!ok[v])continue;if(color[z]===1)return {loop:true,maxD:depth,cycle:queue.slice(queue.findIndex(y=>y[0]===v&&y[1]===b)).map(y=>y.slice(0,2))};if(!color[z])queue.push([v,b,d+1,0]);
 }return {loop:false,maxD:depth};
}else{
const out=new Int8Array(L),Q=new Int32Array(L);let head=0,tail=0,n=0;const lengths=new Int32Array(L);let maxD=0;
for(let a=1;a<=A;a++)for(let q=0;q<W;q++)if(ok[q]){let i=a*W+q;n++;out[i]=+(a>1&&ok[(q+2*(a-1))%W])+ +(a<A&&ok[(q+2*(a+1))%W]);if(!out[i])Q[tail++]=i;}
while(head<tail){const i=Q[head++],a=Math.floor(i/W),q=i%W,p=(q-2*a%W+W)%W;if(!ok[p])continue;for(const b of [a-1,a+1]){if(b<1||b>A)continue;const j=b*W+p;lengths[j]=Math.max(lengths[j],lengths[i]+1);if(!--out[j]){Q[tail++]=j;maxD=Math.max(maxD,lengths[j]);}}}
return {loop:n>tail,surv:n-tail,maxD,seed:out[a0*W+q0%W]>0?null:lengths[a0*W+q0%W]};
}
}

function core17(A,W=255255){
const ok=new Uint8Array(W).fill(1);for(const p of [3,5,7,11,13,17])if(W%p===0)for(let j=0;j<W;j+=p)ok[j]=0;
const L=(A+1)*W, out=new Int8Array(L),Q=new Int32Array(L),to=new Int32Array(L).fill(-1);let head=0,tail=0;
for(let a=1;a<=A;a++)for(let q=0;q<W;q++)if(ok[q]){const i=a*W+q;out[i]=+(a>1&&ok[(q+2*(a-1))%W])+ +(a<A&&ok[(q+2*(a+1))%W]);if(!out[i])Q[tail++]=i;}
while(head<tail){const i=Q[head++],a=Math.floor(i/W),q=i%W,p=(q-2*a%W+W)%W;if(!ok[p])continue;if(a>1&&!--out[(a-1)*W+p])Q[tail++]=(a-1)*W+p;if(a<A&&!--out[(a+1)*W+p])Q[tail++]=(a+1)*W+p;}
let nodes=[];for(let i=W;i<L;i++)if(out[i]>0){to[i]=nodes.length;nodes.push(i);}
return [Int32Array.from(nodes,i=>Math.floor(i/W)),Int32Array.from(nodes,i=>i%W),Int32Array.from(nodes,i=>{const a=Math.floor(i/W),q=i%W;return a>1?to[(a-1)*W+(q+2*(a-1))%W]:-1;}),Int32Array.from(nodes,i=>{const a=Math.floor(i/W),q=i%W;return a<A?to[(a+1)*W+(q+2*(a+1))%W]:-1;})];
}
function lift(g,p){
const [h,q,minus,plus]=g,n=h.length,L=n*p;
const out=new Int8Array(L),prev0=new Int32Array(n).fill(-1),prev1=new Int32Array(n).fill(-1), Q=new Int32Array(L),to=new Int32Array(L).fill(-1);
let head=0,tail=0;const len=new Int32Array(L);let longest=0;
for(let j=0;j<n;j++){if(minus[j]>=0)prev0[minus[j]]=j;if(plus[j]>=0)prev1[plus[j]]=j;}
for(let j=0;j<n;j++)for(let r=1;r<p;r++){const i=p*j+r;out[i]=+(minus[j]>=0&&(r+2*h[minus[j]])%p!==0)+ +(plus[j]>=0&&(r+2*h[plus[j]])%p!==0);if(!out[i])Q[tail++]=i;}
while(head<tail){const i=Q[head++],j=Math.floor(i/p),r=(i%p-2*h[j]%p+p)%p;if(!r)continue;for(const pred of [prev0[j],prev1[j]]){if(pred<0)continue;const k=pred*p+r;len[k]=Math.max(len[k],len[i]+1);if(!--out[k]){Q[tail++]=k;longest=Math.max(longest,len[k]);}}}
const s=[];for(let i=0;i<L;i++)if(out[i]>0){to[i]=s.length;s.push(i);}
const parent=i=>Math.floor(i/p),edge=(i,arr)=>{const j=arr[parent(i)];return j>=0?to[p*j+(i%p+2*h[j])%p]:-1;};
return [Int32Array.from(s,i=>h[parent(i)]),Int32Array.from(s,i=>i),Int32Array.from(s,i=>edge(i,minus)),Int32Array.from(s,i=>edge(i,plus)),longest];
}

function assert(x) { if (!x) throw Error("certificate failed"); }
for (const [W,A,D] of [[3,1,0],[15,3,7],[105,10,45],[1155,12,143],
                       [15015,27,801],[255255,48,6447]]) {
 const lower=wheel(W,A,37,4,"all"),upper=wheel(W,A+1,37,4,"all");
 assert(!lower.loop&&lower.maxD===D&&upper.loop);
}
const cyl=wheel(255255,49).cycle;
assert(cyl.length===10730 && cyl.reduce((s,z)=>s+2*z[1],0)===510510);
for (const [A,count] of [[49,426870],[50,436274],[51,440068]]) {
 const lower=wheel(255255,A,37,4,"all");
 assert(lower.surv===count && lower.maxD===294);
 let core=core17(A);
 assert(core[0].length===count);
 const next=lift(core,19);
 assert(!next[0].length && next[4]===494);
}
console.log("sharp through 17; prime-19 cap-51 bound",494+1+294);
```
