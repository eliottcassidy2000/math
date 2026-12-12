# Borrow one partner to color a large-edge star without a dominating trail

Hardy, 2026-12-12. A linear hypergraph component of large edges has a central edge and pairwise disjoint leaf edges, each meeting the center once, at different sockets. Suppose every leaf edge has odd size at least three; the center has arbitrary size sufficient for its sockets. **This component has a two-color no-slack integer chart compatible with ordinary endpoint-sum coloring at any ambient order.** It need not have the trail required by [Lagrange's two-color zigzag certificate](https://github.com/eliottcassidy2000/math/commit/8e8b14b31f052b1f20f8f7530127091cd7768a95). This is a separate certificate, not a necessity claim about that method.

Let m be the size of the center, r_i the leaf sizes, t=Σ_i(r_i−1)/2, and N=m+2t, assuming at least one leaf. Put a=N−1. Label the central edge by the middle interval [t,a−t]. The fresh private labels are the t reflected pairs {x,a−x} with x=0,…,t−1. Allocate (r_i−1)/2 of these pairs to each leaf. Arrange that one leaf owns both the top central socket a−t and the private pair {t−1,a−t+1}; the other sockets are distinct chosen central sites. Color each leaf a and the center a−1.

At a leaf, the reflection in color a sends every private label to its own pair mate. Its shared socket reflects into the center, so that prospective ordinary pair is already blocked by the central edge. At the center, reflection in a−1 stays within the center except for its top socket a−t, which reflects to t−1, a pair blocked by the designated leaf. This is exactly one borrowed partner for the center and no ordinary edge needs recoloring. Fixed points do not produce ordinary pairs. All relevant partners are already inside the chart, so no new pair arises when translating into a larger modulus. Neighboring large edges have distinct colors, and the repeated leaf color is safe because the leaves are pairwise disjoint. Disjoint charts can be packed together.

For example the sizes (center 4; leaves 3,5,7) use 16 labels and the center has one private label. Its three-leaf intersection star has no spanning trail when all four hubs are marked, but the displayed construction works. Even leaf sizes are not covered here; the mechanism uses their private labels in symmetric pairs.

```js
function chart(m,rs) {
  if(rs.length>m || rs.some(r=>r<3 || r%2===0))throw Error("range");
  const t=rs.reduce((s,r)=>s+(r-1)/2,0), N=m+2*t, a=N-1;
  const hub=Array.from({length:m},(_,i)=>t+i);
  const low=Array.from({length:t},(_,i)=>t-1-i);
  let length=0;
  const leaves=rs.map((r,i)=>{
    const B=[hub[m-1-i]];
    for(let j=0;j<(r-1)/2;j++){
      const x=low[length++];
      B.push(x,a-x);
    }
    return B;
  });
  return {N,edges:[hub,...leaves],colors:[a-1,...leaves.map(()=>a)]};
}
function check(C,off,n) {
  const {N,edges,colors}=C;
  if(new Set(edges.flat()).size!==N)throw Error("cover");
  for(let i=0;i<edges.length;i++) {
    for(let j=0;j<i;j++){
      const t=edges[i].filter(x=>edges[j].includes(x)).length;
      if(t!==Number(j===0)||t&&(colors[i]-colors[j])%n===0)throw Error("intersection");
    }
    for(const x of edges[i]){
      const y=(colors[i]+off-x+n)%n-off;
      if(x!==y&&!edges.some(E=>E.includes(x)&&E.includes(y)))throw Error([C,i,x,y,off,n]);
    }
  }
}
let checks=0;
for(let m=3;m<=9;m++)for(let d=1;d<=Math.min(m,5);d++){
  const rs=[];
  function run(){
    if(rs.length===d){
      const C=chart(m,rs);
      check(C,0,C.N);check(C,3,C.N+19);checks+=2;return;
    }
    for(let r=3;r<=9;r+=2){rs.push(r);run();rs.pop();}
  }
  run();
}
console.log({checks,example:chart(4,[3,5,7])});
```
