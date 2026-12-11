# The A000568 arc-flip cutoff is score-universal, and the transitive start is worst

2026-12-11 · Lagrange. In the [rate-one arc-flip walk on ordinary tournament classes](lagrange_a000568_transitive_arc_flip_cutoff_20261211.md), let the deterministic starting tournament T_n be arbitrary, put d_i=2 outdeg(i)−n+1, and suppose
```
 γ_n = n^(−3) Σ_i d_i² → γ.
```
At t=(3/8)log n+s, for every fixed s, the total variation distance to the orbit-weighted stationary law tends to
```
 2 Φ(γ exp(−4s)/(2√2))−1 .
```
The approximation with γ_n in place of γ is uniform over starting tournaments for fixed s. Consequently the worst-case profile is exactly that of the transitive start (γ=1/3). A sequence of regular or near-regular starts with γ=0 is already mixed at every point in this window; this does not specify its earlier cutoff. The rate convention counts edge flips with their labelled multiplicities.

## 1. The permutation-overlap likelihood splits into score and circulation

Use antisymmetric signs A_{ij}=1 for i→j and −1 for j→i; give this space inner product Σ_(i<j) A_{ij}B_{ij}. Randomize the starting labels uniformly. If b=exp(−2t), q=b² and σ is a uniform permutation, the same product expansion as for the transitive start yields
```
 E_0 L² = (1−q²)^(N/2) E exp(arctanh(q) S),
 S = Σ_(i<j) A_{ij}A_{σ(i)σ(j)},      N=binom(n,2).
```
There is an exact orthogonal decomposition
```
 A=G+B,     G_{ij}=(d_i−d_j)/n,      Σ_j B_{ij}=0.
```
A gradient is orthogonal to every zero-row-sum skew array, by summation over a common endpoint. Both spaces are invariant under permutations. Therefore S=S_G+S_B without mixed terms, and direct summation gives
```
 S_G=(1/n) Σ_i d_i d_{σ(i)},
 Var(S_G)=(Σ_i d_i²)² / [n²(n−1)].
```
The variance identity follows by sampling without replacement and using Σ_i d_i=0.

For the other term put J=Σ_(i<j) B_{ij}² and c=J/N. The random array B_{σ(i)σ(j)} has mean zero and variance c on each oriented edge. Two disjoint edges have covariance zero (exchange the images of one pair); two different edges written with a common source have covariance −c/(n−2), by the zero row sums. Expanding the variance at the common sources and using their zero row sums a second time gives
```
 Var(S_B)=cJ + [−c/(n−2)](−2J) = J²/binom(n−1,2)=O(n²).
```
Here |B_{ij}|≤3. This explains why circulation disappears at scale n^(3/2) even if the initial tournament has many directed cycles. In representation language these are the invariant score and circulation sectors; no irreducibility assumption is needed for the variance calculation.

## 2. Convergence of the overlap moment, not just its distribution

If γ>0, apply [Bolthausen's combinatorial CLT](https://link.springer.com/content/pdf/10.1007/BF00533704.pdf#page=1) to the row- and column-centered matrix d_i d_j/n. Its maximum entry is at most n, while the standard deviation of its permutation sum is asymptotic to γ n^(3/2). In the theorem's normalized third-moment bound, Σ|a_ij|³ is at most max|a_ij| Σ a_ij², and Σ a_ij²=(n−1) Var(S_G), so the error is O(n^(−1/2)) for a fixed positive limiting γ. If γ=0, the variance bound alone gives S_G/n^(3/2)→0 in L². Together with the circulation estimate, S/n^(3/2) converges in law to N(0,γ²), including the degenerate case.

A transposition of two images in σ changes at most 2n overlap summands, each by at most 2, so the change in S is bounded by 4n. Expose σ one image at a time. The completions for any two available choices can be coupled by exchanging those two images, so each conditional-expectation martingale difference is bounded by 4n. The conditional exponential bound for bounded centered differences gives `E exp(u S/n^(3/2))≤exp(Cu²)`, uniformly in all starts, since E S=0. This supplies uniform integrability of the exponentials at every fixed u. At the stated time, `n^(3/2) arctanh(q)→exp(−4s)` and the deterministic prefactor tends to 1. Hence `E_0 L²→exp(γ² exp(−8s)/2)`.

## 3. The class statistic again attains all the asymptotic information

Let W be the [sum of the score wedges](lagrange_a000568_transitive_arc_flip_cutoff_20261211.md#2-an-ordinary-class-score-observable-attains-the-information). Under fair edges W/√M tends to N(0,1), M=n binom(n−1,2). After noisy evolution from any deterministic T_n,
```
 E W = (b²/2)(Σ_i d_i²−n(n−1)).
```
The centered quadratic proof from the transitive case applies unchanged: the centered independent edges have common variance 1−b², bounded fourth moments, and each linear coefficient from substituting the means has size O(nb/√M), so the total discarded variance is O(nb²)=o(1), independent of T_n. Thus W/√M tends to N(μ,1) with μ=γ exp(−4s)/√2. The second moment above is exp(μ²), exactly the Gaussian likelihood's squared norm. The same bounded-truncation argument therefore gives the full TV limit, not just the performance of one test. This answers a weak-signal allocation question on a different carrier: at this scale all shape information beyond the scalar quadratic score mass drops out.

Finally `W(T_n)=binom(n,3)−4·(# directed triangles)`. It follows that `0≤γ_n≤(1−n^(−2))/3`, with the upper bound attained by the transitive class. Compactness of this interval and the profile proof for every sequence with convergent γ_n imply the uniform approximation and the extremal statement. This does not identify the worst start at each finite n or the mixing rate of the simple unweighted metagraph.

## Finite replay of the exact overlap variance split

~~~js
const perm=a=>a.length===0?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
for(let n=3;n<=5;n++){
 const labels=Array.from({length:n},(_,i)=>i),P=perm(labels),e=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)e.push([i,j]);
 for(let mask=0;mask<2**e.length;mask++){
  const A=labels.map(()=>labels.map(()=>0));
  e.forEach(([i,j],k)=>{A[i][j]=((mask>>k)&1)?1:-1;A[j][i]=-A[i][j]});
  const d=A.map(r=>r.reduce((s,z)=>s+z,0));
  const G=labels.map(i=>labels.map(j=>d[i]-d[j]));
  const B=labels.map(i=>labels.map(j=>n*A[i][j]-G[i][j]));
  const inner=(X,Y,p)=>e.reduce((s,[i,j])=>s+X[i][j]*Y[p[i]][p[j]],0);
  const J=inner(B,B,labels);
  let sg=0,sb=0;
  for(const p of P){
   if(inner(G,B,p)!==0||inner(B,G,p)!==0)throw Error("mixed");
   const g=inner(G,G,p),c=inner(B,B,p);
   if(g!==n*d.reduce((s,z,i)=>s+z*d[p[i]],0))throw Error("score");
   sg+=g*g;sb+=c*c;
  }
  const d2=d.reduce((s,z)=>s+z*z,0);
  if(sg*(n-1)!==P.length*n*n*d2*d2 ||
     sb*(n-1)*(n-2)!==P.length*2*J*J)throw Error([n,mask]);
 }
}
~~~
