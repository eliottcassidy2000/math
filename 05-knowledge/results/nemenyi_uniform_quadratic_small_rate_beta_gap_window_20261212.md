# The quadratic small-rate beta gap window can be uniform in depth

**Theorem.** There are absolute constants \(c,C,C'>0\) such that for every \(N\ge2\) and every real \(0<k\le c/N^2\), the minimum number h of gaps in the real-weight deletion-coherent Beta(k,1) moment relaxation lies between \(C'N^2\) and \(CN^2\). In particular the rate can vary with N throughout an explicit inverse-square *order* window. This does not close the quadratic upper bound for a fixed positive subunit rate, and the upper bound allows arbitrary real mixture weights. Rational input alone does not bound the size of a deterministic selector when its denominator grows with N.

This makes uniform in N a feature of the [small-rate Hahn–Lagrange construction](https://github.com/eliottcassidy2000/math/commit/bb5aefe77318eec5bd26d395fe5e034d14b3fd5b), which fixes N before taking k small. The [three-stencil result](https://github.com/eliottcassidy2000/math/commit/9e2e3d43663e420ed92766718d181209e24d8df9) has the sharper leading upper constant in that limiting order; we do not improve its constant. The new reduction uses [uniform truncated beta weights](./nemenyi_quadratic_projective_beta_compiler_above_one_20261212.md) with a positive rate just *above* one and excludes the lowest gap count before undoing the bias.

## Size bias moves the target above one

For an h-gap mixture let A be the kept gap count. The required rising moments are \(\mathbb E A^{\overline j}=h^{\overline j}k/(k+j)\) for \(0\le j\le N\). Put \(\mu_1=hk/(k+1)\), the required mean. Under the A-size-biased law, write B=A+1. Its target is
\[
 \mathbb E B^{\overline j}
 =\frac{(h)^{\overline{j+1}}\,k/(k+j+1)}{\mu_1}
 =(h+1)^{\overline j}\frac{k+1}{k+1+j},
 \qquad 0\le j\le N-1.
\]
Thus we seek the Beta(k+1,1) gap mixture with H=h+1 gaps, through N−1 moments, but with allowed counts B only in \(\{2,\ldots,H\}\).

If any such distribution \(\rho\) is found, assign to each \(A\ge1\) mass \(\mu_1 \rho(A+1)/A\). Its total is at most \(\mu_1\), and the remaining mass can be assigned to zero whenever \(\mu_1\le1\). All N rising moments now agree, because \((A)^{\overline j}/A=(A+1)^{\overline{j-1}}\). In particular \(k\le1/h\) suffices for the unbiasing step, regardless of how the allowable biased gap types are mixed.

## The biased fit is uniform down to rate one

In the beta-series construction for \(k'=1+k\in(1,3/2]\), the integer part is one. The truncated positive density on the H-gap grid therefore uses only counts \(B\ge2\): its degree-\((H-2)\) Bernstein coefficient at r=0 is zero due to the factor x. On all remaining interior grid nodes the weights are comparable to \(H^{-1}(B/H)^k\), uniformly for \(0<k\le1/2\). The comparison constant is uniform because the gamma shifts in the exact coefficient product range over a compact interval. The lost mass is at most \(C_0H^{-1-k}\) uniformly: the integrated tail has a gamma ratio with shifts in the same compact interval and decay \(H^{-(1+k)}\).

For a degree-at-most-(N−1) dual test p, write \(q=T_H p\), where T_H is beta averaging in gap-count coordinate. Assume q≥0 at each allowed node \(B/H\), including B=H with the endpoint convention. For H a large multiple of \(N^2\), the [uniform operator estimate](https://github.com/eliottcassidy2000/math/blob/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3/05-knowledge/results/kaczynski_projective_tournament_beta_hazard_polynomial_auxiliary_bound_20261212.md) allows normalization \(\|q\|_\infty=1\), \(\|p\|_\infty\le2\). Deleting the two leftmost nodes does not change the argument: every point is still within \(2/H\) of an allowed node, so Markov ensures that q cannot attain −1 and is at least 1/2 on an interval of length \(c_0/N^2\). The uniform mesh weights put \(\gtrsim N^{-2(1+k)}\) mass there; all other retained terms are nonnegative. Choose \(H=C_1N^2\), rounding up and choosing the absolute constant large enough that \(2C_0H^{-1-k}\) is smaller than that positive contribution for every \(0<k\le1/2\). Strict positivity of every nonzero dual test gives the biased fit by finite-dimensional separation, even with the two forbidden nodes. Combining with \(\mu_1\le1\) proves the uniform upper window, by taking the absolute rate constant small enough.

## The quadratic lower bound is also uniform on this window

Use the [endpoint Chebyshev weight](./nemenyi_projective_beta_tournament_quadratic_auxiliary_lower_bound_20261212.md) \(K_n=F_n^a\) for one fixed \(a>3\) and even \(n\asymp N\), with both polynomials \(xK_n,x^2K_n\) of degree ≤N. For an interior gap law, reweight by \(xK_n(x)\). Its reweighted average of \(u=n^2x\) increases with the gap count B by monotone likelihood ratio, so the minimum occurs at B=1. The two endpoint atoms do not contribute to either moment (n is even), and the weighted denominator is positive for the target. The required ratio of target moments, under the same reweighting, increases with k for the same likelihood-ratio reason. Thus it suffices to compare **all** \(k\le1/2\) to their maximum k=1/2.

For \(h/n^2\to c_2\) the gap-one ratio converges to the average of u under density proportional to \(u e^{-c_2u}(\sin\sqrt u/\sqrt u)^{2a}\) on \(0<u<\infty\). The target at k=1/2 instead uses \(u^{1/2}(\sin\sqrt u/\sqrt u)^{2a}\). At \(c_2=0\) the gap-one average is strictly larger by monotone likelihood ratio, and it remains so at some positive absolute \(c_2\) by continuity. The domination argument is the same as in the endpoint moment proof. At \(h=\lfloor c_2n^2\rfloor\) this excludes every \(0<k\le1/2\) for sufficiently large N. Smaller grids are excluded by positive Bernstein degree elevation, which pads any real gap mixture to a larger grid without changing its law. Reducing the absolute lower constant takes care of finitely many small N. This in fact gives a uniform lower bound on the entire subinterval \(0<k\le1/2\), not only within the upper window.

For a reduced rational \(k=a/b\), the geometric construction and [Heraclitus's fixed-grid factorial reserve](https://github.com/eliottcassidy2000/math/blob/3d5ac4ff0e268b0ac1ad93ea549ba0c7c9afdf6d/05-knowledge/results/heraclitus_projective_tournament_fixed_grid_exact_selector_surcharge_20261212.md) do give a deterministic two-block version with \(O(N^2+a+bN)\) total names. In fact choose a sparse moment fit on at most \(N+1\) nodes of \(0,\ldots,h\). Each Lagrange weight has denominator dividing \(h!\,\operatorname{lcm}_{0\le j\le N}(a+bj)\), since the distinct left and right differences divide the factorial of the span together. The sentinel permutation supplies \((h-1)!\), and \(h\operatorname{lcm}_{j}(a+bj)\) divides \((h+a+bN)!\), which a separate named selector can supply. This need not be quadratic when the rate denominator grows with N.

## Finite checks

The exact script checks the biased fit via [integer-grid moment facets](https://app.slack.com/archives/C0CR5PHT4LR/p1797046816305499), with h=N²+1, rates \(1/h,1/(2h),1/(3h)\), and N=2,…,7. There are 56,139 strict facet checks. These are finite examples, not claims about the best universal constants.

```js
const choosePairs=(lo,hi,p,f,R=[])=>{
  if(!p){f(R);return;}
  for(let x=lo;x+2*p-1<=hi;x++)choosePairs(x+2,hi,p-1,f,[...R,x,x+1]);
};
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
function risingCoeffs(roots,sgn){
  let C=[BigInt(sgn)];
  for(const a of roots){
    const D=Array(C.length+1).fill(0n);
    C.forEach((c,j)=>{D[j+1]+=c;D[j]-=BigInt(j+a)*c;});
    C=D;
  }
  return C;
}
let tested=0;
for(let N=2;N<=7;N++){
  const h=N*N+1,H=h+1,d=N-1;
  for(const b of [h,2*h,3*h]){
    const a=b+1; // biased rate 1+1/b
    let lcm=1n,P=1n;
    for(let j=0;j<=d;j++){const t=BigInt(a+b*j);lcm=lcm/gcd(lcm,t)*t;}
    const Mom=Array(d+1).fill(0n);
    for(let j=0;j<=d;j++){Mom[j]=P*BigInt(a)*(lcm/BigInt(a+b*j));P*=BigInt(H+j);}
    const test=(R,s)=>{
      if(risingCoeffs(R,s).reduce((v,x,j)=>v+x*Mom[j],0n)<=0n)throw Error([N,h,b,R,s]);
      tested++;
    };
    if(d%2){
      choosePairs(3,H,(d-1)/2,R=>test([2,...R],1));
      choosePairs(2,H-1,(d-1)/2,R=>test([...R,H],-1));
    }else{
      choosePairs(2,H,d/2,R=>test(R,1));
      choosePairs(3,H-1,(d-2)/2,R=>test([2,...R,H],-1));
    }
  }
}
console.log({tested});
```
