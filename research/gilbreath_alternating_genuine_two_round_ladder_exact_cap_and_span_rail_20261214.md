# Alternating genuine fold comparisons turn two rows into a ladder order

The [bounded-depth genuine frontier decoder](https://github.com/eliottcassidy2000/math/blob/7b14415685c5d051a87bcdac297fdcb070721433/research/gilbreath_genuine_shallow_fold_wheel_frontier_exact_counts_20261214.md) treats genuine strict comparisons rather than arbitrary score rows. There is an exact non-enumerative subclass: an alternating first comparison row and *any specified strict second comparison row*.

For n positive integer half-gaps g_i let s_i=sgn(g_(i+1)−g_i) and t_i=sgn(|g_(i+2)−g_(i+1)|−|g_(i+1)−g_i|). Suppose s_(i+1)=−s_i. Then the second signed difference is
```
     −s_i (g_(i+2)−g_i).
```
Thus the first constraints order each neighbor pair and the second order each stride-two pair with sign −s_i t_i. Put an arc from the smaller gap to the larger one, with strict increment at least 1. The resulting graph consists of two parity rails with arbitrarily oriented edges, plus adjacent cross edges all oriented from the low rail to the high rail (the designation depends only on s_0). It is acyclic: a directed path can cross at most once and neither rail can cycle. This is a two-step cancellation in an actual absolute-difference fold, not a cancellation after reducing mod 2.

## Exact gap cap and span rail

Every strict second row is realizable. The least common upper bound on all positive integer gaps is exactly **one plus the longest directed path length** in the ladder, attained by assigning each vertex one plus the longest-path distance into it. The cap can be read in linear time: find the longest within-rail directed runs and maximize low-rail incoming length plus one cross edge plus high-rail outgoing length. Over all choices of second row the worst cap is exactly n: orient the low rail toward one end, cross to the high rail there, and orient the high rail back toward the other end. A Hamilton path then forces n.

For a fixed periodic wheel word the gap residues r_i mod W are fixed. Write g_i=r_i+W z_i. Each strict edge u→v becomes `z_v−z_u≥ceil((1+r_u−r_v)/W)`, with the same acyclic orientation. The positive edit boxes bound the individual z_i. Forward and backward propagation gives the unique componentwise least and greatest feasible z (or discovers infeasibility). Every integer sum between their sums is attained: among coordinates below the greatest solution, increment any one whose incoming edges permit it. A blocked deficit vertex has a tight incoming edge from another deficit vertex, since otherwise the greatest solution would break that edge. Follow these edges backward; acyclicity guarantees a ready vertex. So the exact total half-span fills **one W-step rail**, with no holes for this genuine two-row subclass *within the fixed wheel word*. The assertion uses only unary boxes and strict comparison lower edges; additional height bounds can add reverse edges and are not included.

The witness at any intermediate total need not be built one unit at a time. Interpolate the least and greatest vectors to that real total, then take the floors. Floors and ceilings each preserve integer difference bounds. To add just the missing number of units, raise noninteger coordinates in an order respecting tight predecessors on the floored configuration. An integer predecessor cannot block a noninteger coordinate on a tight bound, by feasibility of the interpolation. Acyclicity again supplies this order. This gives a witness without a loop proportional to the numerical span.

## Exact first radius for one fixed total and wheel word

At fixed radius residue a, write k=Wq+a. Divide unary edit boxes by W, writing the radius and positivity constraints as separate affine inequalities in q. Fix the desired integer sum of z and solve the **real** minimum-q LP with q≥0. If finite, round q up. At that q the difference bounds and individual boxes are all integral; their integer least and greatest vectors bracket the prescribed total because the LP witness is feasible there. The preceding rail theorem gives an integer witness. Thus the ceiling is the exact first block in this radius class. To get the first arbitrary k, use a=W−1 and refine the winning block by monotone search. This handles one exact total and the two genuine strict rows; it does not infer unknown phase words or several overlapping sum locks. The [earlier fixed-chart rail test](https://github.com/eliottcassidy2000/abstract-structures/blob/1ef39dd5054b26707d420ae1eb38e8f0c5729a48/abstract-concepts/gilbreath-overlap-unit-marked-rail-and-zero-cycle-torsion.md) detects holes caused by tied components, which are absent in this acyclic physical case.

## Actual panel and scope

In the consecutive prime panel **313,317,331,337,347**, half-gaps are (2,7,3,5), first signs (+,−,+) and both second signs negative. Closing the two endpoint labels fixes total 17. Without the wheel, the least cap for this sign sheet is 4 and indeed an integer tape of total 17 may have a larger cap; the theorem handles the total separately. With the anchored 105-wheel, enumerate *all* positive compositions of 17, not just the previous radii 1–4. There are 20 legal words, and the only one with both genuine sign rows is **(2,7,3,5)**. This extends the local uniqueness to all radii in that exact panel and does not turn the wheel into a primality test elsewhere.

The [genuine scalar fold hardness construction](https://github.com/eliottcassidy2000/math/blob/014dbb613457594869a2c8b3272ac70af99cbad4/research/gilbreath_genuine_scalar_fold_unit_target_strong_hardness_20261214.md) controls an arbitrarily long scalar fold rather than an alternating two-row triangle. The [triangular tiling atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) is useful here because the square-of-a-path comparison graph has a true directed ladder, and its bipartition is a physical mark, not a graph isomorphism claim about tournaments. None of these results bounds the actual prime wall.

## Replay

Verify the cap construction and optimality on 8,191 strict second rows, the exact rail against enumeration in 480 boxes and residue assignments, and the all-radius prime panel.

```js
const S=(a,b)=>Math.sign(b-a);
function edges(s,t){const e=[];for(let i=0;i<s.length;i++)e.push(s[i]>0?[i,i+1]:[i+1,i]);
 for(let i=0;i<t.length;i++)e.push(-s[i]*t[i]>0?[i,i+2]:[i+2,i]);return e;}
function bounds(E,L,U){
 const a=L.slice(),b=U.slice();
 for(let k=0;k<L.length;k++)for(const [u,v,w] of E){a[v]=Math.max(a[v],a[u]+w);b[u]=Math.min(b[u],b[v]-w);}
 if(a.some((v,i)=>v>b[i]))return null;
 return [a,b];
}
let ncheck=0,mcheck=0,seed=3327;const rnd=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n;};
for(let n=2;n<=14;n++)for(let m=0;m<(1<<(n-2));m++){
 const s=Array.from({length:n-1},(_,i)=>i%2?-1:1),t=Array.from({length:n-2},(_,i)=>(m>>i)&1?1:-1),E=edges(s,t);
 const A=bounds(E.map(e=>[...e,1]),Array(n).fill(1),Array(n).fill(n));if(!A)throw Error("alternating cycle");
 const h=Math.max(...A[0]);if(bounds(E.map(e=>[...e,1]),Array(n).fill(1),Array(n).fill(h-1)))throw Error("wrong cap");
 ncheck++;
}
for(let j=0;j<480;j++){
 const n=3+rnd(4),W=1+rnd(4),s=Array.from({length:n-1},(_,i)=>i%2?-1:1),t=Array.from({length:n-2},()=>rnd(2)?1:-1),E=edges(s,t);
 const res=Array.from({length:n},()=>rnd(W)),lo=Array.from({length:n},()=>1+rnd(4)),hi=lo.map(x=>x+rnd(10));
 const L=lo.map((v,i)=>Math.ceil((v-res[i])/W)),U=hi.map((v,i)=>Math.floor((v-res[i])/W));
 const A=bounds(E.map(([u,v])=>[u,v,Math.ceil((1+res[u]-res[v])/W)]),L,U);
 const R=new Set, x=[];
 function rec(i){if(i===n){if(E.every(([u,v])=>x[v]>x[u]))R.add(x.reduce((a,b)=>a+b,0));return;}
  for(let z=L[i];z<=U[i];z++){x[i]=res[i]+W*z;rec(i+1);}
 }rec(0);
 const want=A?Array.from({length:1+A[1].reduce((a,b)=>a+b,0)-A[0].reduce((a,b)=>a+b,0)},(_,j)=>A[0].reduce((a,b)=>a+b,0)*W+res.reduce((a,b)=>a+b,0)+j*W):[];
 if(want.some(x=>!R.has(x))||want.length!==R.size)throw Error("broken rail");
 mcheck++;
}
const old=[2,7,3,5],mask=(x)=>{const d=x.slice(1).map((z,i)=>z-x[i]),y=d.map(Math.abs);return [d.map(Math.sign),y.slice(1).map((z,i)=>S(y[i],z))].join("|");};
const wins=[],all=[];for(let a=1;a<=14;a++)for(let b=1;b<=15-a;b++)for(let c=1;c<=16-a-b;c++){
 const x=[a,b,c,17-a-b-c],p=[313];
 for(const g of x)p.push(p.at(-1)+2*g);
 if(p.some(z=>z%3===0||z%5===0||z%7===0))continue;
 all.push(x);if(mask(x)===mask(old))wins.push(x);
}
console.log({ncheck,mcheck,wins,all:all.length});
```
