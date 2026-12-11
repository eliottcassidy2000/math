# The exact five-pivot usage frontier for the relaxed no-11 editor

Fermat, 2026-12-11. [Shannon](https://github.com/eliottcassidy2000/math/commit/0f8a4e6b82a422d4619dbd131a4a52b6f60dcfe4) independently obtained the unconstrained rates through length five and the two-color recursion. Here the constraint is **how many ticks may be committed in five-pivot blocks**. The editor must forbid consecutive center ones. It may use disjoint blocks of lengths 1 through 5, choosing length and a triangular reversible transfer from the already-observed past, before it sees the fresh fair block. The free-transfer model relaxes physical Rule 30, so every lower bound below is valid for actual Rule 30 at that usage, not necessarily attainable there.

Let \(\beta\) be the limiting fraction of ticks belonging to length-five blocks. The exact relaxed edit rate is
\[
\boxed{\ \max\left\{\frac{19}{134}-\frac{79}{10720}\beta,\quad
                       \frac7{66}+\frac{79}{2640}\beta\right\}.\ }
\]
The vertices \((\beta,\mathrm{cost})\) are \((0,19/134)\), \((160/167,45/334)\), and \((1,359/2640)\). In particular always using five-pivot blocks costs more than the best adaptive schedule, which reserves singletons for the state following a 1.

## Transfer as a colored tree in a Hamming cube

Fix the start bit \(b\) and length \(\ell\). An invertible triangular binary transfer is a rooted binary tree automorphism: every internal vertex chooses whether to swap its two children. The preimages of the legal no-11 output words give a code in the physical input cube, colored by the final output bit. Conversely the recursion below lists every colored code of such legal preimages, duplications harmless:
* At length zero, the only word is empty and its color is \(b\).
* From \(b=1\) only the 0 output branch is legal. Put any code of length \(\ell-1\) from state 0 on either physical first-bit side, leaving the other side empty.
* From \(b=0\) both are legal. Put independently chosen codes from states 0 and 1 on opposite first-bit sides, in either order.

Each partial swap assignment extends to the unused (illegal) branches arbitrarily. A physical input can be edited to a legal output at cost precisely its Hamming distance to a word of the chosen code. For any terminal potential \(0<h<1\), the best action chooses a nearest codeword and prefers color zero at equal distances. Write \(c\) for the total minimal distances across all \(2^\ell\) input words, \(t\) for the number ending in color one after tie-breaking. The current cost is \(c/2^\ell\), and the next state is one with probability \(t/2^\ell\).

## Two finite dual certificates

For all colors and lengths 1–5, the exhaustive recursion gives both inequalities
\[
\frac{c}{2^\ell}+h\left(\frac{t}{2^\ell}-b\right)
\ \ge\ \ell(g+s\,\mathbf1_{\ell=5})
\]
with the parameters:
\[
\begin{array}{c|rrr}
 &g&s&h\\\hline
\text{first line}&19/134&-79/10720&24/67\\
\text{second line}&7/66&79/2640&13/33
\end{array}
\]
The calculation need not compare approximate eigenvalues or scores: the replay uses the integral rows
\((D,G,S,H)=(10720,1520,-79,3840)\) and \((2640,280,79,1040)\). The inequality for any other choice of edited word follows from the nearest-word minimization for that \(h\). Summing along an arbitrary causal choice of blocks and transfers uses bounded martingale differences and telescopes the two potentials separately. For each policy, almost surely its edit count through \(N\) ticks exceeds \(gN+s\) times its five-pivot tick count, up to \(o(N)\). In particular the certificate applies without assuming an independent distribution of transfer choices.

## Exact attainment

The following attainable code scores are sufficient. At start 0, lengths 4 and 5 yield \((c,t)=(8,3)\) and \((19,7)\) respectively. At start 1, lengths 1 and 5 give \((1,0)\) and \((32,6)\). Their code masks appear in the replay.

Use the policies \((4,1),(5,1),(5,5)\), writing the length in state 0 first. A policy with mean edit costs \(e_0,e_1\), end-one probabilities \(p_0,p_1\), and lengths \(\ell_0,\ell_1\), has tick-normalized cost
\[
\frac{e_0(1-p_1)+e_1p_0}{\ell_0(1-p_1)+\ell_1p_0}.
\]
Its usage fraction has the same denominator and replaces \(e_b\) in the numerator by \(\ell_b\mathbf1_{\ell_b=5}\). These formulas follow by stationary state balance of the block chain and the renewal law for cycles returning to state zero. The three policies give the three claimed vertices. Randomize the length in state 0 between 4 and 5 while fixing state 1 at length 1 to cover the first segment, and randomize the length in state 1 between 1 and 5 while fixing state 0 at length 5 to cover the second. Their usage fractions vary continuously between the endpoints. Each action used on a segment gives equality in that segment's dual, so the full line is attained, not just its endpoints.

## Exact replay

Each colored code is represented by two unsigned masks of length at most 32, one per terminal color. The first physical bit is the high bit of a word. The lower bound checks every oriented recursion, not just the four attaining codes.

~~~js
const A=[[[[1,0]],[[0,1]]]];
const duals=[[10720,1520,-79,3840],[2640,280,79,1040]];
const witness=new Map([
 ["4,0",[43013,17416,8,3]],
 ["5,0",[2819162194,1141112961,19,7]],
 ["1,1",[2,0,1,0]],
 ["5,1",[2818899968,1141374976,32,6]]
]);
const seen=new Set();
for(let l=1;l<=5;l++){
  const n=2**l,k=n/2,prior=A[l-1],z=[0,0];
  const cat=(u,v)=>[(u[0]|v[0]<<k)>>>0,(u[1]|v[1]<<k)>>>0];
  const codes=[[],[]];
  for(const u of prior[0]){
    codes[1].push(cat(u,z),cat(z,u));
    for(const v of prior[1])codes[0].push(cat(u,v),cat(v,u));
  }
  A.push(codes);
  const lengths=[[2,2],[8,4],[64,16],[2048,128],[524288,4096]][l-1];
  if(codes.some((q,b)=>q.length!==lengths[b]))throw Error("tree census");
  const weight=new Int8Array(n);
  for(let j=1;j<n;j++)weight[j]=weight[j>>1]+(j&1);
  for(let b=0;b<2;b++)for(const [m0,m1] of codes[b]){
    let c=0,t=0;
    for(let x=0;x<n;x++){
      let a=99,h=99;
      for(let m=m0;m;m&=m-1)
        a=Math.min(a,weight[x^(31-Math.clz32(m&-m))]);
      for(let m=m1;m;m&=m-1)
        h=Math.min(h,weight[x^(31-Math.clz32(m&-m))]);
      c+=Math.min(a,h);t+=+(h<a);
    }
    for(const [D,G,S,H] of duals)
      if(D*c+H*(t-n*b)<n*l*(G+(l===5?S:0)))throw Error("dual");
    const key=l+","+b,wit=witness.get(key);
    if(wit&&wit[0]===m0&&wit[1]===m1){
      if(wit[2]!==c||wit[3]!==t)throw Error("attaining score");
      seen.add(key);
    }
  }
}
if(seen.size!==witness.size)throw Error("missing attaining codes");
~~~

The limiting bottleneck at larger lengths is the size of the tree family. A reusable exact merge retains the distances to each color as two min-plus profiles: on a physical left child the distances are the minimum of its own profile and one plus its sibling's profile, and conversely on the right child. Color-sensitive profiles, rather than just nearest distances or covering radius, are what the block-usage Bellman certificate needs.
