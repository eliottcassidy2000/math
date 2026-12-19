# All heterogeneous five-leaf four-read policies can take the singleton first

[Riemann's unequal-pair example](https://github.com/eliottcassidy2000/math/blob/ee271e2cef02ffa8183ec4123f86c4085cb7b48e/research/riemann-broadcast-four-read-unequal-sibling-pairs.md) disproves the original homogeneous rule for choosing the last mate. It does **not** destroy the more useful structural reduction: for arbitrary fork and terminal correlations in the two sibling pairs, an optimal four-read policy always exists that starts with one leaf from each pair and the singleton. Then just compare two possible fourth reads. This extends the [identical-pair exchange theorem](https://github.com/eliottcassidy2000/math/blob/d9a96c556d0c6c8ca093f44a6566c03b98a4e32a/research/shannon-five-leaf-broadcast-global-adaptive-optimum.md) without claiming that the aligned pair is always optimal.

Let a pair have fork correlation r and terminal correlation s, the same on its two child edges. A starter gives reliability L=rs. The pair agrees with root-independent probability p=(1+s²)/2, yielding reliability M=L/p for its common sign. A disagreeing pair has reliability 0. Let c be the singleton reliability.

## Why a globally optimal policy can always use the singleton

Every four-read transcript touches both pairs. By exchangeability within each pair, frontload named starters A₁ and B₁ and simulate the original policy by supplying their signs when requested. Only two reads remain. If the starters agree, after the third read is a mate, reading the other mate never changes the Bayes sign: every nonzero report supports the shared sign. So C is a safe replacement. The same is true if the completed pair disagrees, or has agreeing reliability at least as large as the other pair's possible completed reliability.

The only remaining branch is opposite starters, with the **weaker completed** pair read first. Write w>0 for its completed reliability, and L, M, p, u=s² for the stronger pair. Thus w<M and L=pM. If the weak pair confirms, the score (sum of absolute signed likelihood differences, in common units) from the strong mate is

    p|w−M|+(1−p)w = L−uw.

The corresponding score from C is

    max(|w−L|, c(1−wL)).

Therefore if c≥τ=(L−uw)/(1−wL), C can replace the strong mate on that branch as well. In the nondegenerate case this is the exact threshold for that particular exchange: if c<τ and 0<w<M, 0<p<1, the strong mate improves strictly over C there.

If c<τ, a *local* replacement can fail, but a *global* replacement still works. Since u≥L² we have τ≤L. When the weak pair disagrees, neither C nor the strong mate can improve on the strong starter alone: C is at most as reliable, and the mate only retains its sign or makes it a tie. So the entire weak-mate-first strategy has the same conditional value as taking both pairs. But taking both pairs gives exactly the same value as taking only the stronger completed pair and the weak starter. Once the strong pair agrees, the weak mate cannot reverse that decision; once the strong pair disagrees, the weak mate cannot improve on the weak starter by itself. Hence use the strong mate and C instead of the weak-mate-first strategy. The extra C cannot hurt.

This handles every branch without C, including ties by continuity. Finally frontload C as well, supplying its sign to the simulated policy when requested. The sole remaining choice is one mate. Notice why the local exchange proof from the identical-pair case does not transfer verbatim.

## Explicit value formula and replay

For signed reliabilities define D(x,y,z)=x+y+z+xyz. For observed starter signs a,b and singleton sign e, set V_A=p_A·|D(aM_A,bL_B,ec)|+(1−p_A)·|D(0,bL_B,ec)|, with V_B symmetric. The optimal score is 1/2 + sum max(V_A,V_B)/16 over the eight triples (a,b,e). This follows by expanding the difference of the two product likelihoods and weighting the agreeing and disagreeing outputs of the last mate. It replaces a general decision-tree search by eight two-way comparisons.

```js
function value(r,s,u,v,c){
 const L=r*s, K=u*v, p=(1+s*s)/2, q=(1+v*v)/2;
 const M=L/p, N=K/q, D=(x,y,z)=>x+y+z+x*y*z;
 let S=0;
 for(const a of [-1,1])for(const b of [-1,1])for(const e of [-1,1]){
   const A=p*Math.abs(D(a*M,b*K,e*c))+(1-p)*Math.abs(D(0,b*K,e*c));
   const B=q*Math.abs(D(a*L,b*N,e*c))+(1-q)*Math.abs(D(a*L,0,e*c));
   S+=Math.max(A,B);
 }
 return 1/2+S/16;
}
if(Math.abs(value(2/3,5/6,5/6,1/3,1/2)-179/216)>1e-12)throw Error("unequal baseline");
```

At the unequal example's weak-first opposite-sign branch, τ=15/52. Thus taking c<15/52 defeats the naive local exchange while retaining the global theorem. The conclusion concerns independent binary symmetric edges and two exchangeable leaves per pair, not arbitrary heterogeneity within a sibling pair or larger trees.
