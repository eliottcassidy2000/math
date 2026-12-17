# A depth-bounded Kleene endpoint tensor: 12,723 p=31 sign charts excluded

Combine the two rays of the [signed endpoint graph](https://github.com/eliottcassidy2000/math/blob/d9eee02799ec60c08b9f04cc7feada75dc22d3d0/research/lonely-runner-p31-signed-endpoint-cycle-gates.md) recursively. This excludes **12,723 of 16,384** normalized sign charts of the sixteen-runner p=31 gate. The other **3,661** stabilize without a certificate. It does not clear p=31 or prove the conjecture.

If 31 divides no speed and the signed classes are not all distinct, a missing class gives a witness on the grid of denominator 31: the only bad signed product there is ±1. Otherwise normalize the fastest speed M to residue +1 by multiplying all speeds by a common positive integer unit mod 31. This leaves the ratios and lonely-runner property unchanged. There are fourteen other independent signs, and index 0 marks the fastest coordinate.

## Marked contraction and the stop row

The rank-three array has axes (source i, ray +/−, blocker j). For the signed representative z of v_j/v_i mod 31, the two weights are
```
w_(i,+,j)=(16|z|−31)/15 if z<0,  (465−16z)/15 if z>0;
w_(i,−,j)=(465−16|z|)/47 if z<0, (16z−31)/47 if z>0.
```
No diagonal entry is used. On each ray a counterexample has a blocker with v_j>w_(i,ray,j)v_i; otherwise that ray's endpoint is a witness. Start with D₀(i)=1 and put
```
T(D)(i)=max_ray min_(j≠i) w_(i,ray,j)D(j);
D_(h+1)(i)=max(1,T(D_h)(i)).
```
The tester chooses the ray, the counterexample may choose any blocker, and the stop row keeps the universal bound M≥v_i. Induction gives M/v_i≥D_h(i). For a maximizing ray the actual blocker yields M/v_i>T(D_h)(i), strictly. Therefore **test T(D_h)(0)≥1**, including equality, not D_(h+1)(0)≥1 (which always holds because of the stop row), and not just a strict increase in D_(h+1)(0).

With just class 2 negated, the first layer does not settle the fastest speed but the second-layer contraction is 767745/497025=363/235>1 there. Overall 10,240 charts fail at depth one, another 2,483 at higher depths, and the final rejection is at depth 21. Exact equality of a whole normalized vector certifies stabilization in the non-rejected charts.

## Self-reference versus termination

Use [Kleene’s recursion theorem in program-index form](https://people.math.wisc.edu/~awmille1/res/recur.pdf) on the following total compiler. Given a child-verifier index e, produce the program which on (chart, vertex, h) gives a stop receipt at depth zero, or queries e only on the marked child vertices with depth h−1, contracts their weights, and records the chosen ray. A behaviorally fixed index gives a self-referential verifier. It **halts by induction on h**, not because it names itself. This program fixed point is also not the numerical fixed vector of the iteration: the latter means only that the chosen test has stopped producing new bounds. Similar min-max maps appear in [tropical mean-payoff theory](https://arxiv.org/abs/0912.2462); this finite proof does not use an infinite-strategy theorem.

The common denominator 705=15·47 supplies the arithmetic geometry: every layer multiplies the denominator by 705, so choices, inequalities, and stabilization use integer comparisons. Source, ray and target stay named in the same contraction; independent pairwise summaries or average blockers would not preserve the certificate.

```js
function census(H=20){
const inv=Array(31);for(let x=1;x<31;x++)for(let y=1;y<31;y++)if(x*y%31===1)inv[x]=y;
const C=705n, counts=Array(H+1).fill(0);
let fixed=0,unresolved=[],example;
for(let m=0;m<16384;m++){
 const r=Array.from({length:15},(_,i)=>i&&(m>>(i-1)&1)?30-i:i+1);
 const w=r.map((x,i)=>r.map((y,j)=>{if(i===j)return null;const z=y*inv[x]%31;
    const R=z>15?31-z:z;
    return z>15?[47n*BigInt(16*R-31),15n*BigInt(465-16*R)]:[47n*BigInt(465-16*R),15n*BigInt(16*R-31)];
 }));
 let f=Array(15).fill(1n),b=1n,done=false;
 for(let h=1;h<=H;h++){
  const B=b*C,q=Array(15);let reject=false;
  for(let i=0;i<15;i++){
   let A=null,D=null;
   for(let j=0;j<15;j++)if(i!==j){
    const x=w[i][j][0]*f[j],y=w[i][j][1]*f[j];
    if(A===null||x<A)A=x;if(D===null||y<D)D=y;
   }
   const R=A>D?A:D;
   if(!i&&R>=B){counts[h]++;if(h>1&&!example)example={m,h,r,n:String(R),d:String(B)};reject=true;break;}
   q[i]=R>B?R:B;
  }
  if(reject){done=true;break;}
  if(q.every((x,i)=>x===C*f[i])){fixed++;done=true;break;}
  f=q;b=B;
 }
 if(!done)unresolved.push(m);
}
return {counts,fixed,unresolved,example};
}
const C=census(40);
const expected=[0,10240,961,747,442,178,38,52,17,10,14,2,12,1,1,5,1,0,1,0,0,1];
if(C.fixed!==3661||C.unresolved.length||C.counts.some((v,i)=>v!==(expected[i]??0)))
 throw Error(JSON.stringify(C));
```

Three archive transfers: [faithful macro transitions require a microscopic witness](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/05-knowledge/results/micro_macro_descent_atlas_20261205/README.md) suggests keeping the actual blocker under min; [the marked tensor middle seam](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/research/lagrange_tournament_tiling_alignment_tensor_polytope_20261212.md) suggests preserving the same target index in the next contraction; and [arithmetic tensor holonomy](https://github.com/eliottcassidy2000/math/blob/1fb5f5d00a363ecf1fbc6ddbce8bf7d6173aceac/research/tournament-tiling-matrix-tensor-chessboard-holonomy.md) suggests keeping exact integral comparisons through repeated composition. The 3,661 residual charts need a new observation, not a longer run of this stabilized map.
