# A sharp clock for higher digits of an optimal Smith quotient

The [rotating shortened kernel](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d780cb01edf5f46ad4a51a5e6419d2c31ade2999/notes/project11-rotating-shortened-pivots-no-common-smith-basis.md) forces the residue direction of the optimal rank-one quotient to change. The phenomenon reaches **any fixed number of higher digits**, with an exact local switching speed. At marked precisions we prescribe the *whole* primitive slope modulo \(\pi^h\), not just its reduction. Two successive prescribed slopes agreeing through \(c\) digits but not \(c+1\) need at least **\(2(h-c)\)** further precision digits in this lattice-shape model. A single shortened two-cycle realizes every such itinerary at this speed.

## Shape and exact speed

For a primitive projective form \(\phi\) on \(R^2\), write
\[
 K(g,\phi)=\pi^g\{x:\phi(x)\equiv0\bmod\pi^h\}.
\]
For a split rank-one read \(f\), the saving from the shortened edge is the valuation of \(f(K)\), by the fixed-quotient formula in the rotating kernel note. In a basis consisting of a primitive generator of \(\ker\phi\) and a preimage of 1 under \(\phi\), it is
\[
 g+\min\{h,v_\pi(\det(f,\phi))\}.
\]
Hence the optimum is \(g+h\) exactly at the prescribed projective slope modulo \(\pi^h\), and missing by at most \(e<h\) means matching its prefix modulo \(\pi^{h-e}\).

An integral shortened map has kernel lattices with \(K_{n+1}\subseteq K_n\) and \(\pi K_n\subseteq K_{n+1}\): the image condition is membership in the fixed tree image plus \(\pi^n\) times the integral target lattice. Let two marked kernels \(K(g,\phi),K(g',\psi)\) occur \(\Delta n\) digits apart, and put \(c=\min(h,v_\pi(\det(\phi,\psi)))\). The first containment forces \(g'-g\ge h-c\), by testing a primitive vector of \(\ker\psi\) in the second lattice against \(\phi\). The second containment forces \(\Delta n-(g'-g)\ge h-c\), by exchanging the two forms and testing the scaled old kernel. These also cover \(c=h\), when only the square scales remain. Their sum is the speed lower bound.

## A fixed integral chart attains the whole itinerary

Choose distinct successive prescribed directions \(\phi_i\) modulo \(\pi^h\). Put \(g_1=0\),
\[
 g_{i+1}-g_i=h-c(\phi_i,\phi_{i+1}),\qquad n_i=2g_i+h.
\]
Take an independent target coordinate for each row of the following table. A leaf contributes the diagonal ideal indicated in the second column; quotient by its image. Use a primitive rank-one edge for the other side of the cycle, as in the rotating-kernel model.

| Return row | Tree ideal in that target coordinate |
|---|---|
| \(\pi^{g_i}\phi_i\) | \(\pi^{2g_i+h}R\) |
| \(\pi^{g_i+h}x\) | \(\pi^{2g_i+h}R\) |
| \(\pi^{g_i+h}y\) | \(\pi^{2g_i+h}R\) |

At precision \(n_i\), the \(i\)-rows force exactly the square scale \(g_i\) and the prescribed direction at \(h\) further digits. The coordinate rows from any other date impose at most the square scale. A foreign marked row \(j\) imposes exponent \((\min(n_i,2g_j+h)-g_j)_+\), at most \(g_i+h-|g_i-g_j|\) when that upper bound is nonnegative, and zero otherwise. The distance \(h-c\) is ultrametric on projective residue prefixes. Therefore \(|g_i-g_j|\ge h-c(\phi_i,\phi_j)\) along the chosen itinerary and the foreign marked row also vanishes at the required precision on \(K(g_i,\phi_i)\). All desired kernels are realized by one integral chart with one incoming leaf, attaining every successive lower bound. This construction uses the independent target coordinates shown; it does not optimize the target rank.

## Full census of slope prefixes

There are \(N_k=(q+1)q^{k-1}\) projective prefixes at depth \(k\ge1\). A bank that includes an optimal integral quotient at every marked date needs exactly \(N_h\) quotients to visit them all. Allowing additive error \(e<h\) lowers the exact bank to \(N_{h-e}\); error at least \(h\) needs one. This is a bank size over the selected dates, not a noisy query count.

The earliest possible last marked date when visiting **all** depth-\(h\) directions in this shape model is
\[
 h+2\sum_{k=1}^h(N_k-1).
\]
The first date is at least \(h\), since the kernel contains \(\pi^n R^2\). Between two leaves \(h-c\) counts the number of prefix levels at which their addresses differ, and any complete tour must change level-\(k\) prefixes at least \(N_k-1\) times. Ordering the residue-tree leaves consecutively inside every subtree attains all those bounds at once. Over \(\mathbb F_2\) at \(h=2\) this gives six different slopes and first/last marked dates \(2,16\), with gaps \(2,4,2,4,2\).

The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) separates a visible projective direction from its higher digits. The [named-link nesting](https://github.com/eliottcassidy2000/math/blob/6edbffe4c8f3d7c86913003530133918333c0935/research/project11_ternary_master_cycle_nested_erasure_frontier.md) suggests testing whether one read can serve all budgets, while the [marked Mills clock](https://github.com/eliottcassidy2000/math/commit/11d5b443a42df3660a33032894198a2ec60d9368) suggests separating clock time from the name of the winning phase. Here the projective prefix metric gives the exact time cost. It is a local shortened-module construction, not a model for how a released Lean proof selects its global pivot.

## Small replay

The binary level-two order \((1,0),(1,2),(1,1),(1,3),(0,1),(2,1)\) realizes the stated clock. The following checks that the row equations give the exact target kernel at every marked date by enumerating the rescaled vectors at each date. The two background rows force the scale before the search, and the marked kernel contains \(\pi^{g_i+h}R^2\), so the check on residues modulo \(2^h\) suffices.

~~~js
const h=2,V=[[1,0],[1,2],[1,1],[1,3],[0,1],[2,1]], G=[0,1,3,4,6,7];
for(let i=0;i<V.length;i++){
 const n=2*G[i]+h;
 for(let x=0;x<4;x++)for(let y=0;y<4;y++){
  const current=((V[i][0]*x+V[i][1]*y)%4)===0;
  const passes=V.every(([a,b],j)=>{
    const e=Math.max(0,Math.min(n,2*G[j]+h)-G[j]-G[i]);
    return (a*x+b*y)%(2**e)===0;
  });
  if(current!==passes)throw Error([i,n,x,y]);
 }
}
console.log(G.map(g=>2*g+h));
~~~
