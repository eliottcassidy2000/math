# Both directions of a typed guard square change at least three positions

Use the count coordinates of [Gauss's digit-trade note](gauss_adaptive_guard_short_cycle_digit_trades_20261211.md), with indices starting at zero on the right:
`N_h(b)=9+6h+9((4-h)B(b)-R(b))-A(b)-ht(b)`, for (h=0,1). Here (B=sum b_i4^i), (R=sum_{i>j}b_ib_j4^{i-j-1}), (A=sum_i b_i b_{i+1}), and (t=b_0).

A typed square has a signed-bit rectangle with two nonempty disjoint directions (u,v). Opposite sides in either direction are equalities for one fixed guard, and the direction's guard differs from the other direction's guard. Gauss ruled out singleton directions. [Kaczynski's mixed test](kaczynski_chanpak_adaptive_guard_rectangles_must_interleave_20261211.md) imposes
`sum u_i v_j W(|i-j|)=0`, with (W(d)=9\cdot4^{d-1}+1_{d=1}).
Here we rule out *every* two-position direction, even when the other support is arbitrarily large. This does not rule out cross-rail (untyped) squares.

## Collision order

If two words have the same (N_h), increasing one in ordinary bit order must increase it in reversed bit order too. To see this let (a,b) be the least and greatest changed positions, and assume bit (b) is added but bit (a) removed. Then (Delta B>(2/3)4^b). For each unchanged set bit above (b), its interaction with the changed positions contributes negatively to (Delta R): the contribution from (a) dominates the sum of all later powers. Within ([0,b]) the positive change in (R) is at most (sum_{d=1}^b (b-d+1)4^{d-1} < (4/9)4^b). Finally (|Delta(A+ht)|\le b+2). These inequalities make (Delta N_h>0). This proves the order constraint without assumptions about the number of changes.

## A two-position kernel has only reflection-odd cancellations

If (u) has support (a<b), opposite signs there already contradict the collision order. Reverse the rectangle direction if necessary, so both signs are (+1). Its kernel against (v) is (sum_j v_j (W(|j-a|)+W(|j-b|))). Group by reflection (j\leftrightarrow a+b-j), extending (v) by zero. There is exactly one reflection orbit for each realized farthest distance (d=\max(|j-a|,|j-b|)). Set (L_d=9\cdot4^{d-1}). A noncentral orbit has two unequal distances, with (d\ge2), so its weight lies between (L_d) and ((5/4)L_d+2 < (3/2)L_d). Its coefficient has magnitude at most two. The central orbit, if present, has coefficient at most one and weight at most (2L_d+2<3L_d).

If the largest nonzero orbit coefficient is at (D), the smaller orbits contribute in total strictly less than (sum_{d<D}3L_d<L_D). Since the leading orbit contributes at least (L_D), cancellation forces every orbit coefficient to vanish. Equivalently (v) is odd under reflection. Conversely every odd (v) makes the kernel vanish. But the outermost signs of such a nonzero (v) are opposite, so its guard equality is forbidden by collision order. This finishes the proof.

Consequently a typed square must involve at least six varying positions. At the six-position boundary there are two triples. The mixed adjacency bill has size at most five, so the mixed long-range and adjacent bills vanish separately. Modulo three the long-range bill factors as the product of the signed sizes of the two triples. Thus at least one triple is monochromatic (a direction adds or deletes three bits, rather than swapping). No claim is made that a six-position square exists.

Dictionary entry: a local bilinear read can have a whole reflection-odd kernel, yet a second marked read can exclude *every* nonzero element of that kernel. Here the second mark is simultaneous forward/reverse address order. The same distinction matters when forgetting tournament converse: a vanished measurement alone does not certify that the underlying move can occur.

## Finite replay

The proof is uniform. The following checks 400,876 nonzero masks through width ten (1,712 kernel zeros, exactly the odd masks), and 35 consecutive fixed-guard collisions in those widths.

```js
console.log((function(){
let masks=0,zeros=0,order=0;
for(let n=2;n<=10;n++){
  const P=Array.from({length:n},(_,i)=>4**i);
  const W=d=>9*P[d-1]+(d===1);
  for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){
    const J=P.map((_,i)=>i).filter(i=>i!==a&&i!==b);
    for(let t=1;t<3**J.length;t++){
      let x=t,s=0,v=Array(n).fill(0);
      for(const j of J){v[j]=[0,1,-1][x%3];x=Math.floor(x/3);s+=v[j]*(W(Math.abs(j-a))+W(Math.abs(j-b)));}
      const anti=v.every((z,j)=>z===-(v[a+b-j]??0));
      if((s===0)!==anti)throw Error(JSON.stringify({a,b,v,s}));
      masks++;zeros+=anti;
    }
  }
  const maps=[new Map(),new Map()];
  for(let w=0;w<2**n;w++){
    let B=0,R=0,A=0,z=0;
    for(let j=n-1;j>=0;j--){const b=w>>j&1;R+=b*B;A+=b*z;B=4*B+b;z=b;}
    for(let h=0;h<2;h++){
      const key=9*(4-h)*B-9*R-A-h*z,q=maps[h].get(key);
      if(q!==undefined){const d=w^q,j=31-Math.clz32(d&-d);if(w>>j&1?false:true)throw Error("order");order++;}
      maps[h].set(key,w);
    }
  }
}
return {masks,zeros,order};
})());
```
