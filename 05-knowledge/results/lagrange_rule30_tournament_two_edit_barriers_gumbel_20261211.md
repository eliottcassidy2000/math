# Gumbel windows for the two Rule 30 tournament chart barriers

2026-12-11 · Lagrange · Refines [Ramanujan's competing-partition barrier](https://github.com/eliottcassidy2000/math/commit/1c99e66a2728b519913c921653545c36bc9f60c9) and [first ordinary chart alias](https://github.com/eliottcassidy2000/math/commit/c45babfb49f266ad9941aef253471ecff852ecb4). Choose a uniform ordinary \(n\)-vertex type in the bare Rule 30 age. Almost surely in the asymptotic sense it has a unique split into two transitive wings. On a labelled representative let \(D\) be the fewest edits that make a different split transitive, and \(R\) the first radius at which the split-preserving labelled ball contains two distinct representatives of the same ordinary type. The two barriers have different Gumbel centers.

Take \(q=n/2\) and
\[
 b_n^2=2\log n+\log\log n+\log(4/\pi),\qquad
 u_n^2=3\log n-2\log\log n-2\log(12\sqrt\pi).
\]
Then each of the following converges in distribution to standard Gumbel, with CDF \(\exp(-e^{-x})\):
\[
 b_n\left(\frac{q-2D}{\sqrt q}-b_n\right),\qquad
 u_n\left(\frac{q-2R}{\sqrt q}-u_n\right).
\]
The first alias is a single within-wing transposition. If \(d_*\) is its original separation in that wing's total order, \(2u_nd_*/\sqrt q\) converges to a unit exponential **independent of the alias height**. Ties have probability tending to zero. No assertion of independence between the two Gumbel barriers is made.

## From labels to a random chart

By the [ordinary age census](lagrange_rule30_bare_age_ordinary_speed_20261211.md), one can work in the random marked chart: its independent fair cross bits and wing sizes \(a,b\) with \(|a-q|,|b-q|\le\log n\) transfer the conclusion back to the ordinary law with vanishing total variation. All the estimates below are uniform over these sizes.

## Changing the split: one reflected walk

Use the proved structural reduction in the competing-partition note: with probability \(1-o(1)\), no move of two or more vertices costs at most \(n/4\), and for one vertex the optimum is its row's distance to an insertion cut in the opposite wing's order. For a fair word of length \(m\), write \(S_j\) for its sign walk, and set \(H_m=2\max_{0\le j\le m}S_j-S_m\). The cost is \((m-H_m)/2\).

The exact reflection tail from that note, for \(h\equiv m\bmod2\), is
\[
 \Pr(H_m\ge h)=(h+1)\Pr(S_m=h)+2\Pr(S_m\ge h+2).
\]
At \(h/\sqrt m=y\sim\sqrt{2\log n}\), Stirling gives the first term asymptotic to \(\sqrt{2/\pi}\,y e^{-y^2/2}\); the second is smaller by \(O(y^{-2})\). Rounding to the parity grid and substituting \(m=q+O(\log n)\) change the exponent by \(o(1)\). With \(y=b_n+x/b_n\), the probability of an exceedance for each vertex is \((1+o(1))e^{-x}/n\).

Any fixed set of rows and columns is independent except on their intersection rectangle. Condition on those finitely many bits. Replacing them by fresh bits can change the minimum insertion cost by at most the number of shared entries per word. Therefore the conditional probability for each word lies between the same unconditional tail at thresholds shifted by \(O(1)\) in the unscaled walk, uniformly in the conditioned data. Both bounds have the same asymptotic. The remaining row and column read lists are disjoint. Every fixed factorial moment of the number of exceedances thus tends to the corresponding Poisson moment of mean \(e^{-x}\). Its zero-count probability gives the first Gumbel law.

## Identifying labels: nearby pairs of rows

A relabeling \(f\) preserving the unordered split is an isometry of the labelled chart. A collision between \(Z\) and \(fZ\) inside radius \(r\) costs at least \(\operatorname{dist}(T,fT)\le 2r\). For a transposition \(f\), a midpoint on a split-preserving edit geodesic from \(T\) to \(fT\) gives a collision at \(\lceil\operatorname{dist}(T,fT)/2\rceil\). The midpoint cannot be fixed by \(f\): swapping a pair cannot preserve its arc. A transposition at order gap \(d\) changes \(2d-1\) internal arcs and twice the Hamming distance \(B\) between its two cross words. Thus its exact radius is \(B+d\), where \(B\sim\operatorname{Bin}(m,1/2)\), \(m\) the other wing size.

With probability \(1-o(1)\), every non-transposition has base distance \(>n/2\). For a side-preserving permutation moving three or four vertices the number of moved cross cells is at least \((3/2-o(1))n\); for \(s\ge5\) moved vertices it is at least \(s(n/4-\log n)\). The expected cross discrepancy is half that count. Changing one input bit changes discrepancy by at most two, so bounded differences and the union bound over \(n^s\) permutations give the claim. Side exchanges require equal wings, move all but at most \(a\) of the cross cells as unordered pairs, and the same bound gives probability \(\exp(-\Omega(n^2))\) per exchange. The limiting transposition radius is below \(n/4\), so these relabelings do not compete.

Let \(z=u_n+x/u_n\). For a fixed positive order gap \(d\), a pair exceeds if \((q-2B-2d)/\sqrt q>z\). The binomial moderate-deviation probability is \((1+o(1))\overline\Phi(z+2d/\sqrt q)\) uniformly when the normal argument is between \(z-o(1/z)\) and \(2z\). This is the usual Stirling approximation summed over the binomial tail, with relative error \(o(1)\) for arguments \(O(\sqrt{\log n})\); the bounded lattice and \(O(\log n)\) length error do not change it. Higher arguments can be bounded by the elementary binomial Chernoff tail. There are \(n-2d\) candidate pairs at a small gap across the two wings. Consequently the total mean is asymptotic to
\[
 \frac{n\sqrt q}{2}\int_z^\infty\overline\Phi(y)\,dy
 \ \sim\ \frac{n^{3/2}}{4\sqrt\pi}\frac{e^{-z^2/2}}{z^2}
 \ \longrightarrow\ e^{-x}.
\]
Equivalently for pairs with marks \(t=2u_nd/\sqrt q\) in a fixed interval \(I\subset[0,\infty)\), the mean tends to \(e^{-x}\int_I e^{-t}\,dt\): the step of \(t\) is \(2u_n/\sqrt q\), and the individual tail gains the factor \(e^{-t}\). Pair gaps beyond \(\sqrt q\log\log n/u_n\) have negligible total contribution by the same tail summation.

## Poisson despite shared rows

For a fixed number of candidate transpositions, form in each wing the graph of their endpoint pairs. Conditional on all bits between their left and right endpoint sets, the two remaining wings' read lists are independent. The conditioning deletes only a bounded number of columns from each compared row; changing these fixed contributions shifts the binomial threshold by \(O(1)\). For a forest of transposition pairs within one wing, the edge XORs at each surviving column are independent fair bits: choose a root bit in each tree and specify all edge XORs to recover every other bit.

If a connected component of the tested pair graph uses \(c\) vertices, its probability of joint exceedance is at most the probability of the \(c-1\) spanning-tree conditions. Uniformly on retained gaps, this is bounded by \(n^{-3(c-1)/2}\) times a power of \(\log n\). The number of placements of that component is \(O_r(n L^{c-1})\), \(L=\sqrt q\log\log n/u_n\), by following the distances along the spanning tree. Thus each component of size \(c\ge3\) loses a factor at least \(n^{-(c-2)}\) up to powers of logs. For a component of size two the total placements weighted by its marginal stay bounded by the mean calculation. It follows that overlapping endpoint tuples make a vanishing factorial-moment contribution. For disjoint tuples the forest calculation and bounded cross-wing conditioning give the product of the marginal tails, uniformly. The same argument applies to finitely many disjoint mark boxes by differencing nested tails. Thus the limiting point process of large aliases has intensity \(e^{-x}dx\,e^{-t}dt\), giving both the Gumbel maximum and the independent winning-gap law. The limiting process is simple and has a unique top height; truncating to a fixed high-probability window and then enlarging it justifies the assertion about ties.

In the erasure-bank example, rounding within the clock period leaves a persistent phase in the Gumbel law. Here both height meshes shrink to zero. A different correction survives instead: relatively few short transpositions are viable, and integrating their positional penalty changes the log-log centering from \(+\log\log n\) at the split barrier to \(-2\log\log n\) at the alias barrier.

## Replay

The internal-plus-cross transposition identity is checked on 4,080 exact small patterns. The binomial expectation routine tests the normalization at even sizes; its slow logarithmic convergence is not the asymptotic proof.

```js
function trialExpect(n,x){
 const q=n/2,u=Math.sqrt(3*Math.log(n)-2*Math.log(Math.log(n))-2*Math.log(12*Math.sqrt(Math.PI)));
 const m=Math.floor(q), pmf=Array(m+1).fill(0), j=m>>1;pmf[j]=1;
 for(let i=j;i>0;i--)pmf[i-1]=pmf[i]*i/(m-i+1);
 for(let i=j;i<m;i++)pmf[i+1]=pmf[i]*(m-i)/(i+1);
 const total=pmf.reduce((a,b)=>a+b,0),cdf=[];
 let s=0;for(const a of pmf){s+=a/total;cdf.push(s);}
 let mean=0;
 for(let d=1;d<m;d++){
  const b=Math.ceil((q-2*d-Math.sqrt(q)*(u+x/u))/2)-1;
  if(b>=0)mean+=2*(m-d)*cdf[b];
 }
 return mean;
}
function exactSwap(){
 let checks=0;
 for(let m=2;m<=5;m++)for(let a=0;a<(1<<(2*m));a++)for(let d=1;d<=3;d++){
  const dH=((a&((1<<m)-1))^(a>>m)).toString(2).split("1").length-1;
  let flips=0;
  const n=m+d+1,i=0,j=d,swap=v=>v===i?j:v===j?i:v;
  const A=(u,v)=>{if(u>v)return !A(v,u);if((u<=d)===(v<=d))return true;
   return u===i?!!(a&(1<<(v-d-1))):u===j?!!(a&(1<<(m+v-d-1))):false;
  };
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)flips+=Number(A(u,v)!==A(swap(u),swap(v)));
  if(flips!==2*dH+2*d-1)throw Error("swap metric");
  checks++;
 }
 return checks;
}
console.log({checks:exactSwap(), mean:[128,1024,16384,262144].map(n=>[n,trialExpect(n,0)])});
```
