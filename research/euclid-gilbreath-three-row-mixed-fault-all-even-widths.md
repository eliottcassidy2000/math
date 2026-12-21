# Three rows: exact mixed-fault bank at every even width

[Weil's doubled-cycle construction](https://github.com/eliottcassidy2000/math/blob/a78e9b24bffc66558f929d90a13d7886ea02d287/research/weil-gilbreath-optimal-shallow-mixed-fault-doubled-cycle.md) attains its degree lower bound at h=3k-1 phases. The same lower bound is sharp at **every even h>=4**. The exact fixed bank for one wrong report and one flagged erasure, using only the base row and its next two rows, is **ceil(4(h+1)/3)**. It suffices that the initial lane contain one full h-cell period. In particular the dyadic widths 4,8,16,32,64,128 cost 7,12,23,44,87,172 respectively. This is for the full even phase fibre; no new actual-prime realization at widths above eight is assumed.

Put q=ceil((h+1)/3) and δ=3q-(h+1). Start with q hubs, one the anchor, and double every edge on the q-cycle. For q=2 this means four parallel edges. Initially subdivide each core edge once. In δ distinct gaps leave **one** of the two core edges unsubdivided. Then the graph has h phase vertices and one anchor, and 4q-δ=ceil(4(h+1)/3) edges.

To realize it physically, read along the cycle starting at the anchor. Place the one or two intermediate vertices of each gap before placing its next hub. A gap with both edges subdivided has hub spacing three, but each *actual edge* has span one or two. A gap with a direct edge has hub spacing two. The path ends at the anchor, whose incident edges are unshifted base reads regardless of separation. No physical report is repeated. Because row offsets one and two give exactly the adjacent and span-two XORs, the bank stays within the first three rows and never reads beyond phase h-1.

A flip separating the hubs crosses at least four core routes, each contributing at least one report. Flips separating no hubs cannot contain the anchor, so they consist only of intermediates; a nonempty even set contains at least two of those, costing at least four. This proves the exact distance. Weil's lower bound applies even for arbitrary pair XORs; the rounding required no extra row or longer edge.

One optional restriction on other optimal banks follows from the same proof. For even h>=8, every phase has degree at least two: a phase of degree one forces all other phases to degree at least three and the anchor to at least four, which exceeds the optimal total; degree zero is still worse. Let b be the number of degree-three phases and t the excess of the degrees above four, including the anchor. Combining the degree inequalities yields b+2t <= 6M-8(h+1)=2δ at optimum. Hence the number of base reads in any optimal bank is at most 4+δ, and the construction above uses four. This is an upper bound, not a full classification of the rounded equality cases.

```js
function bank(h){
 const q=Math.ceil((h+1)/3),remove=3*q-h-1,hubs=[-1],gaps=[];
 let pos=0;
 for(let g=0;g<q;g++){
  const a=[pos++];if(g>=remove)a.push(pos++);
  gaps.push(a);if(g+1<q)hubs.push(pos++);
 }
 const A=[];
 function edge(x,y){if(x===-1)[x,y]=[y,x];
  if(y===-1)A.push([0,x]);else A.push([Math.abs(x-y),Math.min(x,y)]);
 }
 for(let g=0;g<q;g++){
   const l=hubs[g],r=hubs[(g+1)%q];
   for(const v of gaps[g]){edge(l,v);edge(v,r);}
   if(gaps[g].length===1)edge(l,r);
 }
 if(pos!==h||A.length!==Math.ceil(4*(h+1)/3)||new Set(A.map(a=>a.join())).size!==A.length||
    A.some(([d,i])=>i<0||d>2||i+d>=h))throw Error("bank");
 return A;
}
for(const h of [4,6,8,10,12,14,16,32,64,128]){
 const A=bank(h);
 if(h>16)continue;
 let min=Infinity;
 for(let x=1;x<1<<h;x++){
  if(x.toString(2).replaceAll("0","").length%2)continue;
  let d=0;for(const [r,i] of A)d+=(x>>i^(r?x>>(i+r):0))&1;
  min=Math.min(min,d);
 }
 if(min!==4)throw Error("distance");
}
```

This is a finite parity-decoding bound, not a bound on the Gilbreath leading wall or on integer heights.
