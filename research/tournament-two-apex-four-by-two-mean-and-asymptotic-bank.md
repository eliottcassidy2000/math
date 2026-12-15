# Pairing two apex stars beats the one-apex average

The [one-apex pair-sum method](https://github.com/eliottcassidy2000/math/blob/eea488cc567300f07baad78c849753228ffe0222/research/tournament_adaptive_apex_star_pair_sum_exact_mean_20261215.md) has leading mean two thirds of the unknown arcs. Processing *two* apex vertices with their mutual arc already known reduces the leading constant to at most **313/512 ≈ 0.61133** on uniformly oriented labeled tournaments. It still needs at most one exact sum, in the five-label seed.

For a batch of s old labels the cross arcs form a binary 2×s rectangle. Available probes are sums of two entries in one row, sums of opposite-row entries from **distinct** columns, and sums of full 2×2 rectangles modulo four. For the first probe use a third old vertex in the seam. The second arises when the apices are on opposite sides, with the mutual arc and intervening old arc known. For the third the two apices form one duad. Thus the pair-sums read the two-bit sum exactly from the residue, and a rectangle intentionally merges 0 and 4. All addresses exist at s≥3.

The exact optimal means within this local bank are 61/16 for s=3 and 313/64 for s=4. On a remaining candidate set C the uniform prior stays uniform, so the total future cost is |C| plus the minimum, over informative probes, of the sum of child costs; singleton cost is zero. The replay enumerates 15 and 30 distinct probes, obtaining totals 244 over 64 boards and 1252 over 256 boards. Separate four-contact one-apex steps would cost 23/4 on average even when the mutual arc is free.

**Lifting from blocks to an entire tournament.** When adding apices v,w, first read the three pair-sums on any three old anchors for each separate star, recovering those three bits by the triangle equations. Now for distinct old anchors a,b the seam {v,a}|{w,b} reads the mutual arc vw after subtracting known vb, aw and ab. Reserve the three anchors, partition the remaining old labels into batches of four, and use the local bank on each. Conditional on the anchor transcript the other cross arcs remain uniform and independent. Decode leftover arcs against known anchors in O(1) further queries per pair. The leading per-arc cost is (313/64)/8. The initial seed and final unpaired apex, if present, together cost O(n). This proves the advertised global mean upper bound, not global optimality or a noise guarantee. The Gilbreath parallel is to keep the joint comparison before projecting two open interfaces separately; it does not bound prime heights.

~~~js
function probes(k,r){const E=[];for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)if(j>=k&&i<k)E.push([i,j]);const M=new Set();for(let i=0;i<k+r;i++)for(let j=i+1;j<k+r;j++)for(let a=0;a<k+r;a++)for(let b=a+1;b<k+r;b++)if(new Set([i,j,a,b]).size===4){let p=0;for(let e=0;e<E.length;e++){let [x,y]=E[e];if(([i,j].includes(x)&&[a,b].includes(y))||([i,j].includes(y)&&[a,b].includes(x)))p|=1<<e;}if(p)M.add(p)}return [...M];}
const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
function calc(k){let r=2,n=2*k,Q=probes(k,r),W=1<<n;let T=Q.map(q=>Array.from({length:W},(_,x)=>pc(x&q)%4));let m=new Map(),calls=0;
function F(C){if(C.length<2)return 0;let key=C.join(",");if(m.has(key))return m.get(key);calls++;let best=Infinity;
let seen=new Set();for(let A of T){let B=[[],[],[],[]];for(let x of C)B[A[x]].push(x);B=B.filter(z=>z.length);if(B.length===1)continue;B.sort((a,b)=>a[0]-b[0]);let k=B.map(z=>z.join(",")).join("/");if(seen.has(k))continue;seen.add(k);let v=C.length;for(let c of B)v+=F(c);best=Math.min(best,v);}
m.set(key,best);return best;
}
let out=F(Array.from({length:W},(_,x)=>x));console.log({k,n,q:Q.length,calls,out,avg:out/W});}
calc(3);calc(4);
~~~
