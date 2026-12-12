# Identity strips give a larger global gap below 5/8 for the signed-square relay

**Dec 12, 2026.** Let \(G\to B\) be a finite central extension by \(H\cong\mathbf F_2^2\). Suppose \(V\triangleleft B\) is elementary abelian, its full preimage in \(G\) is abelian, and its lift-square map \(q:V\to H\) is onto. Then every set-theoretic section has multiplication success fraction at most
\[
                 \frac58-\frac{2v-v^2}{16},
        \qquad v=\frac{|V|}{|B|}.
\]
This quantifies [Parmenides's strict global gap from one identity cell](https://app.slack.com/archives/C0CR5PHT4LR/p1797049981471659). Rather than using \(W\times W\) alone, it charges **all pairs with at least one input in \(V\)**. The bound still need not be attained. The local \(5/8\) bound away from these strips is [Lagrange's twist-safe four-cell test](https://github.com/eliottcassidy2000/math/commit/1504d6d46ebec33e9ef84da432c0fa02452a7a42).

## One coherent strip block

Choose a two-plane \(W\subset V\) on which \(q\) is an isomorphism. In the two chosen binary coordinates, select commuting lifts of the two generators and use their products as reference lifts \(T_a\), \(a\in\mathbf F_2^2\). Their multiplication carries are coordinatewise multiplication \(a\wedge b\). Pair \(W\) with **any** left coset \(Wy\). Products stay in \(Wy\), so with reference lifts \(T_bY\) for this coset, the same correction function \(g\) occurs on the second input and on the output. If \(f\) is the correction function on \(W\), the defect is
\[
                 a\wedge b+f(a)+g(b)+g(a+b).
\]
This is an actual shared-output-strip constraint, distinct from imposing \(f=g\) on the one identity square.

For \(a\ne0\), the four possibilities for \(b\) split into two pairs \(\{b,b+a\}\). Within a pair the two defects differ by \(a\), so at most one vanishes. Both pairs can yield a success only when their defect cosets modulo \(\langle a\rangle\) coincide. Write \(z=\sum_b g(b)\). Comparing \(b=0\) with \(b\notin\langle a\rangle\) gives the condition \(z+a\wedge b\in\langle a\rangle\). For \(a=1,2,3\) in the binary mask encoding the three necessary conditions are respectively
\[
             z\in\{0,1\},\qquad z\in\{0,2\},\qquad z\in\{1,2\}.
\]
They cannot all hold. Thus the three nonzero rows contribute at most \(2+2+1=5\) successes. The row \(a=0\) contributes four if \(s(1)=1\), zero otherwise. The maxima of 9 and 5 in this block are both exact, as the replay confirms.

## Average the complementary planes

Fix any \(V\)-coset \(Y\), partition it into left \(W\)-cosets, and let \(p_a\) be the success fraction for the fixed first input \(a\) and uniform second input in \(Y\). With \(e=\mathbf1_{s(1)=1}\), the block bound gives
\[
                  \sum_{a\in W}p_a\le e+\tfrac54.
\]
Let \(K=\ker q\). Over all complements \(W\) to \(K\) in \(V\), every element of \(V\setminus K\) belongs to proportion \(1/|K|\) of them: choose a linear splitting once; complements are graphs of all maps from the two-bit quotient to \(K\). The only element of \(K\) in a complement is zero, whose success fraction is \(e\). Cancel that contribution and obtain
\[
       \sum_{a\in V\setminus K}p_a\le \tfrac54 |K|,\qquad
       \sum_{a\in V}p_a\le \tfrac94|K|=\tfrac9{16}|V|.
\]
Thus every \(V\times Y\) block has success at most \(9/16\), and by applying the same argument in the opposite group so does every \(Y\times V\) block. On each other pair of cosets the twist-safe four-cell bound still gives \(5/8\). The two strips cover fraction \(2v-v^2\) of all ordered pairs, proving the theorem.

## Apply to the dyadic order

Use \(I\) with matrices \(\begin{psmallmatrix}a&2b\\c&d\end{psmallmatrix}\), and \(R\subset I\) with \(a=d,\ b=c\pmod2\), as in [the signed-square comparison](https://github.com/eliottcassidy2000/math/commit/129900f1740f5bfb219f07ad273ff143dbba6f0e). For \(k\ge3\), \(V=1+2^{k-1}I\) in the visible quotient has size 16. Its lifts commute, since \(2^{2k-2}I\subseteq2^kR\), and their squares give the projection \(I/2I\to I/R\). The kernel of the unit quotient is the stated central \(H\), and \(V\) is normal. In the visible ring the four coefficients are taken modulo \(2^k\), with the two parity matches. Being a unit is exactly that the common diagonal parity is one: the determinant \(ad-2bc\) is then odd, and the inverse has the same intrinsic parity constraints. Thus \(|B|=2^{4k-3}\) and \(v=2^{7-4k}\).

In particular at \(k=3\) the ceiling becomes \(5/8-63/16384\), rather than a gap of just one ordered pair. In general the gap is of order \(1/|B|\), not \(1/|B|^2\). This does not imply a positive gap uniform in depth, determine the exact optimum, or construct an absolute shtuka.

## Exact controls

The replay exhausts all 65,536 pairs of functions for the strip block and checks the complement incidence for several kernel ranks.

```js
let best=[0,0],hist=[{},{}];
for(let f=0;f<256;f++)for(let g=0;g<256;g++){
 const F=Array.from({length:4},(_,x)=>f>>(2*x)&3);
 const G=Array.from({length:4},(_,x)=>g>>(2*x)&3);
 let n=0;
 for(let a=0;a<4;a++)for(let b=0;b<4;b++)
  n+=Number(((a&b)^F[a]^G[b]^G[a^b])===0);
 const k=Number(!!F[0]);
 best[k]=Math.max(best[k],n);hist[k][n]=(hist[k][n]||0)+1;
}
if(String(best)!=="9,5")throw Error("local maximum");
const dims=[];
for(let d=0;d<=3;d++){
 const K=1<<d,V=4*K,inc=Array(V).fill(0), count=0+K*K;
 for(let u=0;u<K;u++)for(let v=0;v<K;v++){
  const W=[0,K+u,2*K+v,3*K+(u^v)];
  if(new Set(W).size!==4)throw Error("complement");
  for(const x of W)inc[x]++;
 }
 if(inc[0]!==count||inc.slice(1,K).some(Boolean)||inc.slice(K).some(x=>x!==K))throw Error("incidence");
 dims.push([V,count]);
}
console.log({best,hist,complementChecks:dims});
```
