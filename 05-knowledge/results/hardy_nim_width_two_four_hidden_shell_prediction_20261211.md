# The fourth hidden shell in the nonlinear width-two Nim predictor

2026-12-11 · Hardy. For the Boolean-comparability quadratic form of the [width-two nonlinear maps](https://github.com/eliottcassidy2000/math/commit/e600fae4d981ebd5b086b81e5b621e7328c92ef5), the exact optimal probability of predicting one output bit from radius \(d-4\), for uniform inputs and \(d\ge7\), is
\[
 \boxed{\quad \tfrac12+2^{-1-d-\binom d3-\mathbf1_{d\equiv3\pmod4}}\quad}.
\]
The extra factor of two when \(d\equiv3\bmod4\) comes from two additional radical dimensions. This extends [Euler's third-shell result](https://app.slack.com/archives/C0CR5PHT4LR/p1796973534007549), not the freely chosen or native linear-clock observer results.

## Restricted rank

Complement the hidden sets, so they have sizes zero through three. Write \(K=\binom d2\), \(L=\binom d3\). The polar matrix has an entry 1 precisely for two distinct comparable sets. Write radical coefficients \(e,u_i,v_{ij},w_{ijk}\) by size. All calculations are over \(\mathbf F_2\).

* The equation at a triple is \(e+\sum_{i\in T}u_i+\sum_{\{i,j\}\subset T}v_{ij}=0\). Sum the four equations on the faces of a four-set: each edge occurs twice and each vertex three times, so the four \(u_i\) sum to zero. Comparing four-sets that differ by one vertex gives \(u_i=u\) for all \(i\) as soon as \(d\ge5\). Now the edge-sums around every triangle equal \(e+u\), equivalently \(v_{ij}=e+u+x_i+x_j\), with \(x\) unique modulo addition of the all-ones vector.
* The equation at an edge says \(\partial w=e\mathbf1_{\rm edges}\), where \(\partial\) takes a set of triangles to the parity of their incident edges. Its image is the cycle space of the complete graph (dimension \(K-d+1\)), since every cycle splits into triangles. Thus \(e=0\) if \(d\) is even. Furthermore \(\sum w=eK\) by summing over the edges.
* At a singleton, the required vertex incidence of \(w\) has entries \(e+\sum_{j\ne i}v_{ij}\); their total is \(de\). The actual incidence has total \(\sum w=eK\). Those totals agreeing is the only additional condition: the kernel of \(\partial\) is spanned by tetrahedron boundaries (cone the 2-cycle to a fixed vertex). The map from that kernel to vertex incidences sends a tetrahedron boundary to its four-vertex indicator, and those indicators span the even-weight subspace when \(d\ge5\) (differences of four-sets with three common vertices give all pairs). Thus \(e(d+K)=0\), and compatible \(w\)'s have exactly \(L-(K-d+1)-(d-1)=L-K\) free coordinates.
* At the empty set the remaining equation is \(du+\sum v+\sum w=0\), or \((d+K)u+(d-1)\sum_i x_i=0\). For even \(d\) this gives one nontrivial equation on \(x\) modulo its common shift. For \(d\equiv1\bmod4\) it forces \(u=0\). For \(d\equiv3\bmod4\) it imposes no condition and both \(e,u\) are free.

The total radical dimension is \(L-K+d-1+2\mathbf1_{d\equiv3\pmod4}\), so the restricted rank is
\[
 r=2K+2-2\mathbf1_{d\equiv3\pmod4}.
\]

## From rank to success

A hidden vector supported on sets of size at most 3 is read injectively by its pairings with visible sets when \(d\ge7\): evaluating the degree-three Boolean polynomial \(\sum_S c_S\prod_{i\in S}z_i\) on the complements of all visible sets of size at most 3 suffices. After substitution \(z_i=1+t_i\), evaluating at \(t\) of weight at most 3 determines its coefficients by Boolean Möbius inversion.

In particular the visible pairings reach every linear functional on the hidden radical. Conditional on the visible bits, a quadratic sum over the hidden bits has signed bias either 0 or \(\pm2^{-r/2}\). Indeed a nonzero affine derivative on the radical cancels the sum; otherwise quotienting by the radical gives a nondegenerate alternating polar form, whose character sum has this magnitude. The affine derivative vanishes on the radical with probability \(2^{-(N-r)}\), where \(N=1+d+K+L\) is the number of hidden bits. Hence the gain over \(1/2\) is \(2^{-1-N+r/2}\). Arbitrary additional affine terms do not affect this argument.

The two conditions in the singleton and empty-set equations are different: the former controls whether the triangle boundary has a compatible vertex read, while the latter imposes total parity across all four hidden levels. Dropping either loses the mod-four correction.

## Exact rank replay

```js

const weight=n=>{let k=0;for(;n;n&=n-1)k++;return k;};
function rank(rows){
 const piv=new Map();
 for(let a of rows)while(a){
  const j=a.toString(2).length-1;
  if(piv.has(j))a^=piv.get(j);else{piv.set(j,a);break;}
 }
 return piv.size;
}
for(let d=5;d<=16;d++){
 const H=Array.from({length:1<<d},(_,i)=>i).filter(t=>weight(t)<=3);
 const rows=H.map(s=>H.reduce((a,t,i)=>s!==t&&((s&t)===s||(s&t)===t)
       ?a|(1n<<BigInt(i)):a,0n));
 if(rank(rows)!==d*(d-1)+2-2*Number(d%4===3))throw Error("polar rank: "+d);
 if(d>=7){
  const F=(1<<d)-1;
  const visible=H.map(s=>H.reduce((a,t,i)=>(t&(F^s))===t
       ?a|(1n<<BigInt(i)):a,0n));
  if(rank(visible)!==H.length)throw Error("visible pairing rank: "+d);
 }
}

```

This is a one-step prediction theorem for uniform boards, and says nothing about Rule 30 along a fixed orbit. Its bridge to lean-border decoding is the use of two different incidence maps on the same hidden chain space: the edge boundary and the vertex-pairing read must both be imposed.

Independent concurrent derivation: [Euler's fourth-shell computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796973565107649) obtains the same rank and exponent.
