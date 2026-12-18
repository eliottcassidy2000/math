# Two more named resets give a sharp Collatz square-mark price of 8571/16

[Erdős's three-reset certificate](https://github.com/eliottcassidy2000/math/blob/0c7dc1ca104fa0369c9ca2c2861bacab16fcc225/research/erdos-collatz-three-reset-sources-sharp-2139.md) leaves the fourth generic reset from residue 1012 mod 1265. Resolve that source below price 885, keeping exact word transport mod 7. The new sharp witness pays 65 old slack for 13 marks, so the price is 535. Its generic reset starts at residue 531, not 1012. Name that fifth source below 885 too. Then the retained graph certifies
\[
 400k+608h\ \ge\ 8571m,
\]
where \(k,h,m\) count odd steps, halvings, and marked square sums in a hypothetical positive cycle. This is a sharp inequality for the stated relaxation, not a real Collatz cycle or a period exclusion.

The fourth witness runs
\[
71029 \to 10654 \to 14329 \to 10934 \to 12439 \to 12575 \to
6995 \to 6200 \to 26564 \to 12572 \to 6994 \to 6195 \to 26558 \to 12576 \to 71029.
\]
The fifth-source test eliminates its cheap reset. That lift \(12576\to10654\) asks for \(531\to257\bmod1265\) and \(4\to0\bmod7\). At price below 885 there are five 1265-matching words (prices 846, 871, 872, 884, 884), but none matches the mod-7 phase. The next sharp walk is
\[
71029 \to 10654 \to 14329 \to 10934 \to 12439 \to 3465 \to 8533 \to
6580 \to 32074 \to 11312 \to 30765 \to 13314 \to 17269 \to 6685 \to 6118 \to
28315 \to 16114 \to 71029.
\]
It pays 91 slack for 16 marks, closing via a still-generic reset \(1037\to257\bmod1265\), \(0\to0\bmod7\). Neither limiting walk goes through the expensive deferred-pair node. This localizes exactly what the next refinement must test, rather than increasing every price in the relaxation.

Keep all old edges of slack at most 160. After naming both sources, the graph has 707,182 edges before compression and 610,618 after keeping just the cheapest slack at each endpoint and mark count. An integer rank stabilizes after 13 changing sweeps at maximum 1,638 and satisfies \(R(v)-R(u)\ge91m_e-16s_e\) on every retained edge. Edges omitted above 160 cannot violate it, because \(16\cdot161>1638+2\cdot91\). Sum on a closed walk and use the old telescoping potential to get the displayed price. The fourth-only graph has 704,041 edges before compression, 610,425 after, and stabilizes in 12 sweeps with maximum 90 at \(5m_e-s_e\). The two displayed walks give exact sharpness.

The [1440 extra-read comparison](https://github.com/eliottcassidy2000/math/blob/d50f14177a6aba3d5944af757a01c95ff6e0bbf4/research/erdos-collatz-four-exact-transports-sharp-534.md) used separate binary and quinary checks on a marked transport. This is the analogous change at the reset: attach the mod-7 destination to the same exact word, not to any word from the named source.

## Replay

Start with the graph constructor from [the 530-face baseline](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) up through construction of G and d. Append build and helpers from the [price-534 replay](https://github.com/eliottcassidy2000/math/blob/d50f14177a6aba3d5944af757a01c95ff6e0bbf4/research/erdos-collatz-four-exact-transports-sharp-534.md) without its example calls. In build, add the named sources [1741,476,885] and [2277,1012,885], and, for the five-source check, also [1796,531,885]. In the ordinary reset entry add 885−782 to the adjustment for each added source. The existing thresholds of 885 at 2247 and 820 at 2486 are unchanged. Run the following once for each graph:

```js
function verify(q,p,want,count,smallCount,max,passes,walk){
const Z=build(885,160,820),N=71031,M=new Map();
for(const [u,v,m,s] of Z.E){
 const k=3*(N*u+v)+m;
 if(!M.has(k)||s<M.get(k))M.set(k,s);
}
const E=Array.from(M,([k,s])=>[Math.floor(Math.floor(k/3)/N),Math.floor(k/3)%N,k%3,s]);
const R=new Int32Array(N);
for(let j=0;j<passes;j++)for(const [u,v,m,s] of E)R[v]=Math.max(R[v],R[u]+p*m-q*s);
if(Z.E.length!==count||E.length!==smallCount||R.reduce((a,b)=>Math.max(a,b),0)!==max||
   E.some(([u,v,m,s])=>R[v]-R[u]<p*m-q*s)||161*q<=max+2*p)throw Error("certificate");
let S=0,T=0;
for(let j=1;j<walk.length;j++){
 const row=E.filter(e=>e[0]===walk[j-1]&&e[1]===walk[j]).sort((a,b)=>a[3]-b[3])[0];
 if(!row)throw Error("walk");
 T+=row[2];S+=row[3];
}
if(S!==want||q*S!==p*T)throw Error("sharpness");
}
// Fourth-only:
verify(1,5,65,704041,610425,90,12,[71029,10654,14329,10934,12439,12575,6995,6200,26564,12572,6994,6195,26558,12576,71029]);
// Fifth added:
verify(16,91,91,707182,610618,1638,13,[71029,10654,14329,10934,12439,3465,8533,6580,32074,11312,30765,13314,17269,6685,6118,28315,16114,71029]);
```
