# Sharp weighted bipartization for triangular path bundles without a shortest-cycle coloring

Let \(g=2k+1\) with \(k\ge2\). Take three hubs. Between each pair allow any number of internally disjoint paths, all interiors disjoint globally, of length at least \(k\). Give vertices nonnegative weights of sum \(W\) and charge an edge \(uv\) the product \(w_u w_v\). The minimum weighted edge deletion making the graph bipartite is at most \(W^2/g^2\), and the constant is sharp. In particular the [two-apex example missing every \(C_g\)-map](erdos23_two_apex_diagonal_winding_erdos_20261211.md) obeys the sharp bound for **every** \(g\), not only \(g=5\). This is a class result for [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23), not a bound for arbitrary two-apex graphs.

Map each path to the path of length \(k\) or \(k+1\) of its parity in the base with both paths on every pair. Extra length is absorbed by backtracking, so this is a homomorphism. Accumulating weights at image vertices can only increase the cost of a lifted cut. It is enough to prove the result for the six base paths. At \(k=2\) the base maps to the eight-vertex Andrásfai graph as in the cited two-apex note, so the [weighted Andrásfai cut bound](https://itsdavis.com/solved-conjectures/results/heinig-andrasfai-bipartification/proof/) applies. Below \(k\ge3\).

## Four color states give a seven-cycle packing

Let \(c_j\) be the cheapest edge on each of the six paths. For each fixed hub coloring, exactly one of the two paths at each pair has incompatible parity. One can meet the other path without deleting an edge and repair the incompatible one by removing its cheapest edge. Thus the optimal cost \(\tau\) is the minimum of four sums, one per hub coloring up to global complement. Normalize to \(\tau=1\) by scaling weights; zero is trivial.

Regard the four color states as the vertices of \(K_4\). Each path is charged in exactly two states, giving one edge of \(K_4\), with the two paths of a bundle corresponding to opposite edges. The condition \(\tau\ge1\) says the vector \(c\) is a fractional edge cover of \(K_4\): all four incident sums are at least 1. This polyhedron is the convex hull of its minimal integral covers plus the nonnegative orthant. Here is a direct proof of integrality. At an extreme point no edge has value \(>1\), because its two constraints would both have slack. Among the strictly fractional edges a tight endpoint has at least two such edges. There must be at least as many tight endpoint constraints as fractional edges, or the fractional variables could wiggle in their joint kernel. Counting incidences now forces every fractional edge to have both endpoints tight, with fractional degree exactly two. The resulting cycles cannot be even (alternating perturbation). An odd cycle in \(K_4\) is a triangle, and its three tight vertices leave no way to cover the fourth. Thus all extreme points are integral; the recession cone is the nonnegative orthant.

The three matching covers select two paths of the same bundle, forming a length-\(g\) odd cycle, and the four star covers select one incompatible path at each hub pair, forming an odd cycle through all three hubs. There are seven covers, any two sharing at most one path. We get nonnegative coefficients \(\lambda_C\) summing to 1 on these seven cycles, with loads \(t_j=\sum_{C\ni j}\lambda_C\le c_j\).

## Convert the packing to a vertex-mass lower bound

Let \(s=2\lfloor(k-1)/2\rfloor\). Inside each base path there are at least \(s/2\) disjoint edges, so the internal vertex mass on path \(j\) is at least \(s\sqrt{t_j}\). On a cycle \(C\) all edges have product at least \(\lambda_C\), so by multiplying those inequalities and using AM–GM its vertices have total mass at least \(|C|\sqrt{\lambda_C}\).

If some \(\lambda_C\ge1/2\), put \(\epsilon=1-\lambda_C\). Every outside path has load at most \(\epsilon\). When \(C\) is a two-path cycle, every other cycle has at least two paths outside it, so their total load is at least \(2\epsilon\). The internal vertices of outside paths are disjoint from the vertices of \(C\). Using \(\sqrt{t}\ge t/\sqrt{\epsilon}\) on these paths gives
\[
 W\ge g\sqrt{1-\epsilon}+2s\sqrt{\epsilon}.
\]
This is at least \(g\) on \([0,1/2]\) by concavity, since \(2s>(\sqrt2-1)g\) for all \(k\ge3\). If \(C\) is a three-path cycle, each other cycle has at least one outside path and \(|C|\ge3k\). The bound is now \(3k\sqrt{1-\epsilon}+s\sqrt{\epsilon}\), which is strictly above \(g\) at both endpoints of the interval, again sufficient by concavity.

Otherwise every \(\lambda_C\le1/2\). Use a fractional matching on the graph giving at most \(1/4\) of an edge to each path at each hub. Along a path take weights \(1/4,3/4,1/4,\ldots\); if the final entry is \(3/4\), reduce it to \(1/4\). Every interior vertex has load at most 1, and each hub has at most four such endpoint edges. Thus twice the weighted edge sum of \(\sqrt{t_j}\) on this fractional matching is at most \(W\), by \(w_u+w_v\ge2\sqrt{t_j}\) on each edge of path \(j\). The coefficient of \(\sqrt{t_j}\) is \(\ell-1\) for a path of even length \(\ell\), and \(\ell-1/2\) for one of odd length. The coefficients for the two lengths sum to \(2k-1/2\); the smaller is at least \(k-1\), and at \(k=3\) is \(5/2\).

The resulting lower bound is concave in \(\lambda\), so on the simplex capped at \(1/2\) its minimum occurs with exactly two coefficients \(1/2\). If both covers are matchings, it is \(\sqrt2(2k-1/2)>g\). If one is a star, the two covers share one path, and the lower bound is at least the smaller path coefficient times \(1+3/\sqrt2\) (matching and star) or \(1+4/\sqrt2\) (two stars). These both exceed \(g\) for \(k\ge3\). This proves \(W\ge g\) in the normalization.

Concentrating equal weights on a single length-\(g\) pair cycle attains equality. For the base with \(k\ge3\) equality forces exactly this form, up to scaling and the choice of bundle: all intermediate inequalities in the capped and star cases are strict, and the dominant matching estimate is strict unless \(\epsilon=0\). Then AM–GM on its cycle forces equal weights and no mass outside. In the dominant matching case there is also a quantitative gap,
\[
 W-g\ge \big[2s-(\sqrt2-1)g\big]\sqrt{\epsilon},
\]
showing that a near-extremizer concentrates its cycle packing on one bundle.

The integer replay checks all four cut states on 6,960 weighted test boards and 29 equality cases. The proof above applies to arbitrary real nonnegative vertex weights.

~~~js
let seed=271828;function rnd(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%17;}
const hub=[[0,1],[1,2],[2,0]];
let checked=0,sharp=0;
for(let k=2;k<=30;k++){
 for(let s=0;s<240;s++){
  const h=[rnd(),rnd(),rnd()],P=[];
  let W=h.reduce((x,y)=>x+y,0);
  for(let j=0;j<3;j++)for(let u=0;u<2;u++){
   const q=k+u,[a,b]=hub[j],w=[h[a],...Array.from({length:q-1},rnd),h[b]];
   let c=Infinity;
   for(let i=1;i<w.length;i++){c=Math.min(c,w[i]*w[i-1]);if(i<q)W+=w[i];}
   P.push(c);
  }
  let best=Infinity;
  for(let s=0;s<4;s++){
   const color=[0,s&1,s>>1];
   let cost=0;
   for(let j=0;j<3;j++){const [a,b]=hub[j];cost+=P[2*j+((color[a]^color[b])^(k&1)^1)];}
   best=Math.min(best,cost);
  }
  if(best*(2*k+1)**2>W*W)throw Error("weighted bound");
  checked++;
 }
 const P=[1,1,0,0,0,0],g=2*k+1;
 const totals=Array.from({length:4},(_,s)=>{
   const color=[0,s&1,s>>1];return hub.reduce((z,[a,b],j)=>z+P[2*j+((color[a]^color[b])^(k&1)^1)],0);
 });
 if(Math.min(...totals)*g*g!==g*g)throw Error("sharp cycle");
 sharp++;
}
text({checked,sharp});
~~~
