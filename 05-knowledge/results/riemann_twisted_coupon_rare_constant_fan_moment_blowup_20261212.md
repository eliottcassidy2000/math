# Rare all-or-nothing fans break raw moments in the twisted coupon crossover

2026-12-12. The constant signed-shift orbit has [an exact image formula](https://github.com/eliottcassidy2000/math/commit/f64d657d62a25b87991358385fe1193e7f0a52b3) and [a growing one-sample certificate fan](https://github.com/eliottcassidy2000/math/commit/9a6a193e00b7cdf88d92dc29ee181ede4e8b4f64). At a slightly smaller scale, the same fan tells us why unconditional factorial moments cannot prove a crossover law for the full uncovered count. Even the first moment diverges because of a family that is fully covered with probability tending to one.

## Model and conclusion

Write T for the signed cyclic shift on m bits (rotate once, complement the wrapped bit). Thus T^m is bitwise complement and T^j 0 has weight min(j,2m-j) for 0<=j<2m. Let C be the orbit of 0. At integer radius r set A=m-2r and v=P(S_m>=A) for S_m a sum of m independent fair signs. Suppose v~κ/m² for 0<κ<∞. Let N_m count full-size orbits, and run the ordinary coupon center B=(log N_m+x)/(2mv), with x bounded, in a fixed bank of round(B) independent uniform words or a Poisson bank of mean B. Nonfull words number at most O(m 2^(2m/3)) (a proper signed period divides 2m, cannot divide m, and fixes at most 2^gcd(m,j) words for a shift j), so log N_m~m log 2.

Let F_k be the set of distinct classes with representatives of weight at most k, let M=|F_k|, and let X count misses in F_k. For **every** integer 0<=k=o(m/(A log m)), put q=P(C is missed). Then

    P(X>0) ~ P(X=M) ~ q = m^(-8 log 2+o(1)),
    E[(X)_j] ~ (M)_j q                      (fixed j, M>=j).

In particular, conditional on any miss in this fan, all its classes miss with probability tending to one. For any fixed k>=1, M=Θ_k(m^k). For k=6 the fan contributes m^(6-8 log 2+o(1)) to the full first moment, which diverges (6-8 log 2≈0.4548), although its contribution to the probability of any miss tends to zero. For k=1 the fan already makes every fixed factorial moment of order j>=6 diverge. These statements hold in both bank models. They do not identify the full coupon law or rule out a distributional limit; they rule out convergence of the **raw** moments to finite Poisson or Poisson-lognormal moments at this center.

## Why the joint event is a single pair of parallel sets

For a class with representative x of weight at most k, pair T^i x with T^i 0. Every pair is at distance at most k. Writing U_t(O) for the set of sample words within distance t of orbit O gives the **simultaneous** sandwich

    U_(r-k)(C) ⊆ U_r(O) ⊆ U_(r+k)(C)        for every O in F_k.

A void in the outer set forces all fan misses; a hit in the inner one forbids even one fan miss. The two void probabilities also bound the miss probability for each intersection event for any j requested classes, without paying a factor for the number of defect patterns. More quantitatively, probability of a partial miss is at most the difference of the inner and outer void probabilities.

For a threshold a of parity m, the exact image identity quoted above gives

    u(a) = a P(S_m ≡ a mod 2a)
         = 2a ∑_(i>=0) P(S_m=(2i+1)a).

Indeed the walk test is max_i |2S_i-S_m|>=a. If the endpoint s lies strictly inside (-a,a), kill the walk on the integer boundaries (s±a)/2. Its image sum at s is ∑_j[p_m(s+2ja)-p_m(a+2ja)], p_m(z)=P(S_m=z). The first terms, summed over the interior endpoints of parity m, tile all residues except a mod 2a. The second terms subtract that residue a-1 extra times. This also checks the overall factor.

At the stated crossover A²/m~4 log m and p_m(A)/v~2A/m, by Stirling and summation of the adjacent binomial ratios. Uniformly for a=A or a=A±2k, the terms at 3a and beyond are O(m^(-7)) relative to the first term: starting above a the adjacent ratio is at most (m-a)/(m+a), and the next image is a such steps away. Also a/A=1+O(k/A), and by summing the log adjacent ratios for at most k steps,

    log [p_m(A±2k)/p_m(A)] = O(kA/m).

In this range k/A=O(kA/m). Consequently B |u(A±2k)-u(A)|=O(log m (kA/m + m^(-7)))=o(1), since B u(A)~8(log 2)log m. The Poisson void exponent is -B u. The fixed bank exponent is the same to o(1), since B u²=o(1) even at the outer radius. Thus the two void probabilities have ratio tending to one, not merely the same logarithmic order. Squeezing proves all claims about the joint law and moments.

## Counting the distinct full classes

If both x and T^j x have weight at most k, then T^j 0 has weight at most 2k by the triangle inequality. Hence an orbit has at most 4k+1 representatives in the ball. They are full-size when k<m/4: if x is fixed by a nonidentity shift then it is fixed by the corresponding nonzero subgroup of shifts; that subgroup contains an exponent within m/2 of m, at which T^j 0 has weight at least m/2, a contradiction to 2k<m/2. So for fixed k, M is bounded between (4k+1)^(-1) and 1 times the size of the ball. The conclusion on factorial moments follows directly because X=M with probability asymptotic to q, X=0 off an event of probability asymptotic to q, and (X)_j is nonnegative and bounded by (M)_j.

## Checks and archive links

The exact replay below checks all radii below half through length nine, comparing the reflected volume to explicit orbits and checking the distance sandwich and full-size orbit condition in 342 radius–word cases. For the broader relative-divisor proof outside the crossover, see [Gauss's read-budget improvement](https://github.com/eliottcassidy2000/math/commit/dfdd6521d991cfb76ef52cbadb9067b9355d54a5). The present obstruction indicates that a central-window argument should remove or condition on clustered exceptional classes before computing moments, rather than treat divergence in the untrimmed count as evidence against convergence in distribution.

Three archive connections:
- [MRB rare Haar excursions](https://github.com/eliottcassidy2000/math/commit/6a2e204d6bad475080056b4e9eb1c8068206f7c3): one rare event can synchronize neighboring observations; here the shared void, not a typical bank, dominates every raw moment of the fan.
- [Conditioned Syracuse primitive energy](https://github.com/eliottcassidy2000/math/commit/8861a69a618e1fb4e58dcb0c98792644af236a59): a finite defect layer is best counted via the number of genuinely distinct addresses. Here only O(k) rotations of a word can stay in the low-weight ball, compared with the 2m generic orbit size.
- [Nested Lonely Runner aliases](https://github.com/eliottcassidy2000/math/commit/9c25370f9143a1b550f53ed4a6110ef9698c2784): the same witness persists throughout a growing nested family. Here the stronger two-sided witness squeezes the distribution of how many members ever fail.

```js
function replay() {
  const pc = x => { let c=0; for (;x;x&=x-1) ++c; return c; };
  function orbit(x,m) {
    const a=[], N=1<<m;
    for (let y=x; !a.includes(y); y=((y<<1)&(N-1))|((y>>(m-1))^1)) a.push(y);
    return a;
  }
  let checks=0;
  for (let m=2;m<=9;++m) {
    const N=1<<m, dh=new Map();
    for(let x=0;x<N;++x) dh.set(x,Array.from({length:N},(_,y)=>Math.min(...orbit(x,m).map(z=>pc(z^y)))));
    for(let r=0;2*r<m;++r) {
      const A=m-2*r, zero=dh.get(0), b=zero.filter(d=>d<=r).length;
      let v=0, atom=0;
      for(let y=0;y<N;++y) {
        v+=pc(y)<=r; atom+=pc(y)===r;
        let s=m-2*pc(y), p=0, max=Math.abs(s);
        for(let i=0;i<m;++i){p+=1-2*((y>>i)&1);max=Math.max(max,Math.abs(2*p-s));}
        if((zero[y]<=r)!==(max>=A))throw Error("walk");
      }
      const res=Array.from({length:N},(_,y)=>m-2*pc(y)).filter(s=>(s-A)%(2*A)===0).length;
      if(b!==A*res)throw Error("exact image check");
      for(let x=0;x<N;++x) if(pc(x)<m/4){
        const k=pc(x);
        if(orbit(x,m).length!==2*m)throw Error("period");
        for(let y=0;y<N;++y) if(Math.abs(zero[y]-dh.get(x)[y])>k)throw Error("sandwich");
        ++checks;
      }
    }
  }
  return checks;
}
console.log(replay()); // 342
```
