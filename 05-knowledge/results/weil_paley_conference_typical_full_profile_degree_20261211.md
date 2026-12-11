# A factor-two typical-degree saving for Paley conference profiles

Gauss's [two-dimensional quotient theorem](https://github.com/eliottcassidy2000/math/commit/758e9e175083b5ff50fedc4eb16fe7390b1f9e34) realizes **every** projective sign profile when the odd extension degree is roughly at least 2p/log₂ p. A Walsh second moment over target signs, with the Frobenius orbit count kept exact, gives a different threshold: **almost every marked profile** is realized once h is slightly above p/log₂ p; almost none are below that scale. No random probe selection is needed. The factor-two comparison is for almost-every versus a sufficient every-profile bound, not a disproof of earlier universal realization.

## Full-degree sign law, on any fixed probe set

Let p≡3 mod 4 be prime, h≥3 odd, and J any set of m distinct t in F_p. Write q=p^h, K=2^m and
```
D = #{a in F_q : [F_p(a):F_p]=h} = sum_(d|h) mu(h/d) p^d,
W = sum_(d|h) |mu(h/d)| p^(d/2),
C_m = K (m²−3m+4)/4 − 1 − binom(m,2).
```
Sample uniformly from the full-degree elements, and let P be the law of (chi_q(a−t))_(t in J). For m≥1 it satisfies
```
V := K sum_e P(e)² − 1 <= C_m W² / D².
TV(P,uniform) <= sqrt(V)/2.
1/(1+V) <= #{realized e}/K <= min(1,D/(h K)).
```
The upper bound counts Frobenius orbits, all of exact size h, rather than generator elements. For m=p this is exactly the conference sign problem in the marked frame with dual generators 1 and a and the ray at 1 normalized positive. Overall Gauss-sum sign is immaterial after normalization. This counts sign patterns in a specified coordinate frame, not unmarked tournament isomorphism classes.

For a subset S of probes, the unnormalized Walsh coefficient is
```
D P_hat(S) = sum_(d|h) mu(h/d)
             sum_(x in F_(p^d)) chi_(p^d)(product_(t in S)(x−t)).
```
This is Möbius inversion on the subfield lattice; h/d is odd, so restricting the large-field quadratic character gives exactly the subfield quadratic character, including zero. For |S|=1 each subfield sum is 0. For |S|=2 each is −1: the two-root character sum counts a split nondegenerate conic, or divide by the square of x−s and use the fractional-linear map (x−t)/(x−s), whose image is all values except 1 for x≠s. The second coefficient therefore also vanishes exactly since h>1. For |S|≥3, [Weil's character-sum bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) for the squarefree product gives |D P_hat(S)|≤(|S|−1)W. Parseval now bounds V by (W/D)² times sum_(k=3)^m binom(m,k)(k−1)² = C_m. The variation bound is Cauchy–Schwarz on P−uniform. A second Cauchy–Schwarz, restricted to the support, gives the lower occupancy bound. In particular every one- and two-coordinate marginal is exactly uniform in **every** odd h>1.

## The thresholds and an explicit Smith-profile consequence

Uniformly for odd h≥3, D=q(1+o(1)) and W=sqrt(q)(1+o(1)) as p→∞: all proper divisors are at most h/3, and their terms can be bounded by the geometric sums over all integers through floor(h/3). Thus q/(m²2^m)→∞ makes almost all patterns occur and the full-degree model law close to uniform, for every deterministic choice of those m probes. In the opposite regime q/(h2^m)→0 almost every pattern is absent. This lower occupancy also holds if proper-subfield generators are included: at most Σ_(d proper divisor of h) p^d more patterns can appear, and this is o(q/h). For m=p and any fixed delta>0, these include h log₂ p≥(1+delta)p and h log₂ p≤(1−delta)p respectively. More precisely, let h₀ be the smallest odd h≥3 with p^h≥h2^p. All odd degrees h≤h₀−4 have vanishing occupied fraction as p→∞, and all h≥h₀+2 have occupied fraction tending to one. For the first assertion use monotonicity of p^h/h and minimality at h₀−2; for the second use p^(h₀+2)≥p²h₀2^p and the second-moment bound. Only the two degrees h₀−2 and h₀ are left between these guarantees. This does not assert a Poisson law in that gap, or universal profile realization at the typical threshold.

There is also a sufficient degree for **a specified modular rank**, stronger than using every-profile realization. In Gauss's construction take the conference column at the distinguished ray, set its zero entry to +1, and flip k other signs. This gives binom(p,k) different normalized profiles of rank (k+1)(d+1−k), d=(p−1)/2, for 0≤k≤(d−1)/2. If the bound on the missing fraction V/(1+V) is smaller than binom(p,k)/2^p, at least one profile of this rank is an actual quotient. In particular if k/p→x in (0,1/4] and liminf h log₂(p)/p > 2−H₂(x), where H₂ is binary entropy, this rank and hence its integral Smith profile occur. The condition at the top rank is approximately **1.188722 p/log₂ p**. This is just a sufficient asymptotic bound from a fixed flip family, not a claim of optimality (the top rank in particular is already known for cubic quotients). The new quantitative teeth are for prescribed flip ranks and most sign words rather than for the already-known cubic example.

## Exact finite check

Enumerate monic irreducibles of degrees 3 and 5. The signs of f(t) in the replay are the complements of the signs of a−t, which leaves all occupancy/variance quantities unchanged. In degree 5 a reducible polynomial has a factor of degree at most 2; this is why checking both linear roots and irreducible quadratic divisors is complete. Independently compare the histogram's squared mass and its integer Walsh energy, with exact pairwise cancellation and all individual Weil bounds. For example (p,h)=(11,3) gives 440 occupied words out of 2048 with V=3.654545..., whereas (11,5) gives all 2048 occupied, V=0.001751... . These are illustrative finite cases, not the limiting argument.

```js
function check(p,h){
  const L=2**p,counts=new Int32Array(L);
  const chi=new Int8Array(p).fill(-1);chi[0]=0;
  for(let x=1;x<p;x++)chi[x*x%p]=1;
  const mod=x=>((x%p)+p)%p, quad=[];
  if(h===5)for(let a=0;a<p;a++)for(let b=0;b<p;b++)
    if(chi[mod(a*a-4*b)]<0)quad.push([b,a]);
  for(let w=0;w<p**h;w++){
    let z=w, a=[];
    for(let j=0;j<h;j++){a.push(z%p);z=Math.floor(z/p);}
    a.push(1);
    let s=0,ok=true;
    for(let t=0;t<p;t++){
      let v=1;
      for(let j=h-1;j>=0;j--)v=(v*t+a[j])%p;
      if(v===0){ok=false;break;}
      if(chi[v]>0)s|=1<<t;
    }
    if(!ok)continue;
    for(const [b,c] of quad){
      let u=1,v=0;
      for(let j=h-1;j>=0;j--)[u,v]=[mod(a[j]-b*v),mod(u-c*v)];
      if(u===0&&v===0){ok=false;break;}
    }
    if(ok)counts[s]++;
  }
  let M=0,active=0,ss=0;
  for(const n of counts){M+=n;active+=+(n>0);ss+=n*n;}
  if(M!==(p**h-p)/h)throw Error('model count');
  // Exact integer Walsh transform and exact Parseval check.
  let v=counts.slice();
  for(let m=1;m<L;m*=2)for(let j=0;j<L;j+=2*m)
    for(let i=0;i<m;i++){let x=v[j+i],y=v[j+i+m];v[j+i]=x+y;v[j+i+m]=x-y;}
  let ww=0;
  for(let mask=1;mask<L;mask++){
    let wt=0;for(let t=mask;t;t&=t-1)wt++;
    const u=v[mask];ww+=u*u;
    if(wt<=2&&u!==0)throw Error('pairwise balance');
    // h is 3 or 5: the square-root bound simplifies to (p^((h-1)/2)+1)*sqrt(p).
    if(wt>2&&h*h*u*u>(wt-1)**2*p*(p**((h-1)/2)+1)**2)throw Error('Weil bound');
  }
  if(ww!==L*ss-M*M||active*ss<M*M)throw Error('Parseval/support');
  return [p,h,M,active,+((L*ss-M*M)/(M*M)).toFixed(6)];
}
for(const [p,h] of [[3,3],[3,5],[7,3],[7,5],[11,3],[11,5],[19,3]])console.log(check(p,h));
```

## Three archive draws

- [Walsh versus GLMY](https://github.com/eliottcassidy2000/math/commit/fe9c2a31be717dc5f3c303a29d359c3800cfd57e) checks spectral degrees separately by explicit Walsh–Hadamard transform. Here the degree-one and degree-two Walsh layers vanish and can be deleted from the energy budget.
- [Colored packing Burnside](https://github.com/eliottcassidy2000/math/commit/6e85ac32e58e41d8a84f62121d03547ebc7e4981) distinguishes presentation mass from actual orbits; full-degree elements are free Frobenius presentations, not distinct sign models.
- [The 13-adic image and 19-adic fibers](https://github.com/eliottcassidy2000/math/commit/d3fff2538964e206affdc3dc34e4d00f235e9cd1) counts missing classes separately from multiplicities; here the support threshold and the variation of the multiplicities are read from the same collision moment without equating them.
