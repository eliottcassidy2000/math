# Labelled Frobenius repair orbit sizes have an exponentially accurate negative-binomial law

This extends [Fermat's flag orbit weights](https://github.com/eliottcassidy2000/math/commit/ace3b44b5955b8b7ce296d04526d1a43310ee69f) and [Nemenyi's Boltzmann shape limit](https://github.com/eliottcassidy2000/math/commit/ff58d43365b0976c5a346e8898b10bc2a13a1b6a). For a uniformly chosen **labelled** shortest path in a split repair interval of rank \(m\), let \(N\) count strict arc nestings in its geometric flag orbit, and put \(D=\binom m2-N\). For fixed \(p>1\), set \(q=1/p\). Then
\[
 d_{\rm TV}\!\left(D,\ \sum_{j=1}^m G_j\right)\le C_q q^{m/8},
 \qquad \Pr(G_j=i)=(1-q)q^i,
\]
with independent \(G_j\). This is a law for the exponent deficit of the actual orbit weight: that weight is \([m]_p!p^{\binom m2-D}\). The asymptotic fluctuations are normal with mean \(m/(p-1)\) and variance \(mp/(p-1)^2\), and the normalized Gaussian is asymptotically independent of the microscopic seam shape.

The exact low-deficit census is also simple. Among perfect matchings on \(2m\) times, before weighting, the number with \(D=d<m\) is \(\binom{m+d-1}{d}\). At \(d=m\) it is \(\binom{2m-1}{m}-(2m-1)\). Thus the geometric law already has a finite combinatorial shadow at every rank.

## Split the deficit into shape and closing digits

At the \(j\)-th closure of a Dyck word let \(r_j\) be the number of opens still to come. The list \(r=(r_1,\ldots,r_m)\) is nonincreasing, \(0\le r_j\le m-j\), and parametrizes the Dyck word. The height at that closure is \(h_j=m-j+1-r_j\). Put \(A=|r|\). The maximum possible nesting count on this word is \(\sum_j(h_j-1)=\binom m2-A\), because a closure of height \(h_j\) can choose any of the \(h_j\) ranks and has respectively 0 through \(h_j-1\) new nestings. This is the closing-rank dictionary from Fermat's note. On summing the orbit weights for one word, its shape receives weight proportional to
\[
      q^{A}\prod_j(1-q^{h_j}).
\]
Conditional on the shape the remaining deficit is a sum of independent digits \(U_{h_j}\), with \(\Pr(U_h=i)=(1-q)q^i/(1-q^h)\) for \(0\le i<h\).

Here is a quantitative shape replacement. On \(A\le m/4\), only the first \(A\) closures may differ from the all-opens-first word, and the affected heights are at least \(m-2A+1\). Hence replacing their product factors by the all-opens-first factors changes the product by at most \(Aq^{m-2A+1}\), by telescoping factors bounded by 1. The unchanged product for that word is bounded below by \(\prod_{h\ge1}(1-q^h)>0\). The total tail of \(q^A\) over partitions of size \(A>m/4\) is at most \(q^{m/8}\prod_{h\ge1}(1-q^{h/2})^{-1}\), by weighting the same sum at \(\sqrt q\). All partitions with \(A\le m/4\) fit the staircase. After normalization this gives \(O_q(q^{m/8})\) total variation to the ordinary Boltzmann partition of weight proportional to \(q^{|r|}\). For the same small shapes the closure digits can be replaced by independent \(U_1,\ldots,U_m\) in total variation at most \(2Aq^{m-2A+1}\): on each changed height compare both digit laws to an ordinary geometric, losing at most the geometric tail; unchanged digits are coupled identically. Thus the substituted digits may be made independent of the Boltzmann partition.

## Why the partition disappears from the marginal law

Under Boltzmann weighting the number \(M_h\) of parts of size \(h\) is independent geometric with ratio \(q^h\). Independently of these take the truncated closing digits \(U_h\). For each \(h\) the random variable \(U_h+hM_h\) is exactly geometric with ratio \(q\): writing \(i=u+hv\) is unique and multiplying the probabilities gives \((1-q)q^i\). Parts above \(m\) are absent except on an event of probability at most \(\sum_{h>m}q^h\). This proves the stated total variation bound. For the joint Gaussian limit instead couple each \(U_h\) to \(G_h\bmod h\) with the \(G_h\) independent of the shape. The sum of geometric quotients discarded by this reduction is tight (its mean is bounded by \(\sum_h hq^h/(1-q^h)\)), as is the shape size \(A\). On the square-root scale invoking the usual independent-sum CLT therefore leaves the Gaussian independent of the shape.

## Exact first coefficient where the laws differ

Let \(Z_m(q)=\sum_{\mathrm{matchings}}q^D\) as a formal polynomial. From the same Dyck sum,
\[
 (1-q)^m Z_m(q)=\sum_{r\text{ fits}}q^{|r|}\prod_j(1-q^{h_j}).
\]
If \(|r|<m\), the partition fits, since \(r_j\le |r|-j+1\) whenever \(r_j>0\). Replacing a changed factor by its mountain value cannot affect a term below degree \(m\), since \(|r|+h_j\ge m\). The total comparison series is
\[
 \prod_{h=1}^m(1-q^h)\sum_{\text{all partitions }r}q^{|r|}
       =\prod_{h>m}(1-q^h)^{-1},
\]
which has no nonconstant coefficient through degree \(m\). For \(m\ge2\), at degree exactly \(m\) there are two omitted shapes, the full row and column of size \(m\). The factor replacements give \(2m-3\) further negative contributions: equality \(|r|-r_j=j-1\) happens only in a single row at its first closure, or in a single column at its last positive row. These rows and columns have sizes \(1,\ldots,m-1\) and share the single-box case. The omitted-shape count uses \(j(m-j+1)>m\) for \(1<j<m\). At \(m=1\) just the omitted single box contributes. Thus \((1-q)^m Z_m(q)=1-(2m-1)q^m+O(q^{m+1})\), giving the claimed coefficients.

The archive draw was [S305's weight-enumerator approach to tournament tilings](https://github.com/eliottcassidy2000/math/commit/c3b3f223d5de633b17d619d9ef150e0a21766cc9). Here the relevant code is the closing-rank digits. Unlike a fitted Hamilton-count relation, the size law follows exactly from their quotient-and-remainder decomposition. Neither the packet-permutation quotient nor uniform sampling of unlabelled matchings has been substituted for uniform labelled sampling.

The replay compares literal nesting counts across 146,599 matchings with the weighted Dyck recursion and checks 495 low-deficit coefficients through rank 30.

```js
const conv=(a,h)=>{
 let b=Array(a.length+h-1).fill(0n);
 a.forEach((x,i)=>{for(let j=0;j<h;j++)b[i+j]+=x;});return b;
};
const choose=(n,j)=>{let x=1n;for(let k=1;k<=j;k++)x=x*BigInt(n-k+1)/BigInt(k);return x;};
function nestingPoly(m){
 let dp=[[1n]];
 for(let k=0;k<2*m;k++){
  let g=[];
  const add=(h,A)=>{g[h]??=[];A.forEach((x,i)=>g[h][i]=(g[h][i]||0n)+x);};
  for(let h=0;h<dp.length;h++)if(dp[h]){
   if(h<2*m-k)add(h+1,dp[h]);
   if(h)add(h-1,conv(dp[h],h));
  }
  dp=g;
 }
 return dp[0].reverse();
}
let coef=0,literal=0;
for(let m=1;m<=30;m++){
 let P=nestingPoly(m);
 for(let d=0;d<=m;d++){
  let pred=choose(m+d-1,d)-(d===m?BigInt(2*m-1):0n);
  if((P[d]||0n)!==pred)throw Error([m,d]);coef++;
 }
 if(m<=7){
  let Q=Array(P.length).fill(0n);
  function go(pos,arcs,nest){
   if(!pos.length){Q[Q.length-1-nest]++;literal++;return;}
   let a=pos[0];for(let j=1;j<pos.length;j++){
    let b=pos[j],y=arcs.filter(([i,k])=>i<a&&b<k).length;
    go(pos.slice(1,j).concat(pos.slice(j+1)),[...arcs,[a,b]],nest+y);
   }
  }
  go(Array.from({length:2*m},(_,i)=>i),[],0);
  if(String(P)!==String(Q))throw Error("matchings");
 }
}
console.log({coef,literal});
```
