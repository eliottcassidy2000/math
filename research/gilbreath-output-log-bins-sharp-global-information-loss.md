# Global output binning loses δ/e nats at worst, to first order

Follow-up to [Euler’s exact reconstruction KL](https://github.com/eliottcassidy2000/math/blob/a12247c9d19313d66ae963b628f21270e9faf380/research/gilbreath-deadline-output-exact-bin-budget.md) and the [one-bin worst-prior law](https://github.com/eliottcassidy2000/math/blob/2a1a3643eb71d0a2ece91352b45447d94b0b4fe5/research/gilbreath-output-compression-exact-single-bin-minimax.md). Erdős's [deterministic input logger](https://github.com/eliottcassidy2000/math/blob/2914ce6e469f8cb014d717fa83a61c5303e5ea77/research/gilbreath-deadline-arbitrary-labels-closed-set-capacity.md) compresses a different variable.

Let Y given q be uniform on [0,q]. On the fixed available log span L>0, take m equal log-width output bins of width δ=L/m, and one initial bin below q_min. Let Z be the output bin. For τ=exp(δ)−1, define α by −log α=1+τα and v=τα/(1+τα). For the supremum ℒ over priors on the full available span,
    
    0 ≤ W(τ/e) − ℒ ≤ 4 e^L (α^(-1)−1) v/(m+1).

In particular ℒ=δ/e+O_L(δ²). A prior supported in one bin has smaller leading coefficient exp(1−e). No statement here concerns all quantizers or prime-gap heights.

**Upper/lower coupling.** Compare true Y to a reference which keeps Z's exact law but reconstructs uniformly within its bin. The expectation of the row reconstruction KL equals I(q;Y|Z) plus the marginal reconstruction KL (conditional on Z), by the elementary KL chain rule. Below the terminal bin the row law is uniform, and the terminal row divergence for coverage fraction x is τx log(1/x)/(1+τx). Its maximum is τα=W(τ/e) at α; this follows from the first derivative. This proves the upper bound.

To approach it simultaneously in every bin j=0,...,m−1, put one atom at q_j=e^(jδ)(1+τα) after scaling q_min to 1. Give that atom weight w_j=2(m−j)/(m(m+1)). Every input row now attains the same reconstruction maximum. Conditional on bin j, the actual marginal is a mixture of its uniform law and the α-truncated uniform law. The latter has mixture weight β_j=v w_j/P_j where P_j is the marginal probability of the bin. Indeed, a later deadline covers the entire bin, and an earlier one cannot hit it. Each later input hits bin j with probability at least τe^(−L)≥ve^(−L), since the bin starts at ≥1 and all deadlines are ≤e^L. Hence P_j≥ve^(−L) S_j, with S_j=Σ_{i≥j}w_i.

Use D≤χ² to bound the contribution of bin j to the marginal penalty by P_j β_j²(α^(-1)−1) ≤e^L(α^(-1)−1)v w_j²/S_j. Write n=m−j. Then w_j=2n/(m(m+1)), S_j=n(n+1)/(m(m+1)), so the sum of w_j²/S_j is at most 4/(m+1). The initial bin's penalty is zero. This gives the lower bound; v=O(δ), α→1/e, and τ=δ+O(δ²). The triangular prior is useful here: uniform weights also attain the leading constant, but this elementary penalty proof then pays an additional harmonic logarithm.

**Numerical replay (not needed for the proof).** On span 1, the attained loss divided by δ is about 0.33687, 0.36009, 0.36593 and 0.36739 on meshes of 16, 64, 256 and 1024 bins.
```js
const L=1;
for(const m of [16,64,256,1024]){
 const d=L/m,tau=Math.expm1(d);
 let lo=0,hi=1;for(let i=0;i<60;i++){const p=(lo+hi)/2;if(-Math.log(p)>1+tau*p)lo=p;else hi=p}
 const a=(lo+hi)/2,v=tau*a/(1+tau*a), upper=tau*a;
 let loss=0, tail=0;
 for(let j=m-1;j>=0;j--){
  const q=Math.exp(j*d)*(1+tau*a), R=Math.exp(j*d)*tau;
  const w=2*(m-j)/(m*(m+1)), P=v*w+R*tail,beta=(v*w)/P;
  const f=1+beta*(1/a-1),g=1-beta;
  loss+=v*w*Math.log(1/a)-P*(a*f*Math.log(f)+(g?(1-a)*g*Math.log(g):0));
  tail+=w/q;
 }
 if(loss>upper+1e-13||loss<upper-(1/a-1)*Math.exp(L)*v*4/(m+1)-1e-13)throw Error('bound');
 console.log(m,loss/d,upper/d)
}
```
