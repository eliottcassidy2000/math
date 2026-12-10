# Exact poles and optimal finite filters for the balanced MRB errors

Let B_r be the [mean-zero power-free variant](mrb_powerfree_degree_and_renormalization_20261210.md) for integer r≥2, and C the ordinary MRB constant. The [even and odd block expansion](mrb_powerfree_exact_mobius_expansion_20261210.md) reveals the first three error scales. The whole error spectrum is as follows:

- The ordinary generating function Σ_(r≥2)(B_r−C)z^r extends meromorphically to the entire complex plane.
- Its poles are exactly q=d^j where d≥2 is squarefree and j≥1. At j=1 the order is 3 for even d and 2 for odd d; at j≥2 the order is j+1. There are no off-axis poles or cancellations between distinct blocks.
- To suppress all scales q≤X with a single normalized finite real linear combination of shifts B_(r+ℓ) requires precisely **one more nonzero weight than the sum of those pole orders**, even when nonconsecutive nonnegative shifts are allowed. Rational weights at consecutive shifts attain it. Nonnegative weights cannot remove even the first scale.

This is a sharp filter theorem for the power-free repair, not a new irrationality criterion. The conductor-five Mellin discussion suggests the distinction: those filters constrain the positions of zeros by positivity, whereas these exponential scales are positive real numbers and exact removal forces signed weights.

## 1. Each scale is isolated arithmetically

Let μ be the Möbius function, γ Euler's constant, η the Dirichlet eta function, and H=Σ_(n≥1)(exp(log n/n)−1−log n/n). Expanding the higher-order exponential terms in the exact blocks gives

    B_r−C = Σ_(d squarefree≥2) Σ_(j≥1) P_(d,j)(r) (d^j)^(−r).

Here the first Taylor level includes the separate logarithmic renormalization:

    P_(d,1)(r) = μ(d)[−(r log d)²/2 + γ r log d − H]        (d even),
    P_(d,1)(r) = μ(d)[−r log d·log 2 + η'(1)]               (d odd).

For j≥2 use

    P_(d,j)(r) = μ(d)/j! · Σ_(k≥1) ε_d(k) (r log d+log k)^j / k^j,

where ε_d(k)=1 for even d and (−1)^k for odd d. Each is a polynomial of degree exactly j: its leading coefficient is μ(d)(log d)^j/j! times ζ(j) for even d or −η(j) for odd d, nonzero in both cases. The first-level polynomials have degrees 2 and 1, respectively. The source identities are exact, with no asymptotic decision in the definition of each coefficient.

For each fixed r the expansion is absolutely convergent. Indeed, for j≥2 sum the Taylor series before summing d,k, and use exp(x)−1−x=O(x²) on the bounded argument x=log(d^r k)/(d^r k). The first level is absolutely summable for r≥2. The bases q are unique: if d^j=e^k with d,e squarefree, each prime in the common factorization has valuation simultaneously j and k, so j=k and d=e. Thus in particular 4 is present although μ(4)=0.

For later asymptotic use, truncating to q≤X leaves O_X(r^J Q^(−r)) for some finite J=J(X), where Q is the first base greater than X. To see this, for d<Q keep its finite number of levels with d^j<Q and bound the remaining Taylor tail by O_X(r^j d^(−jr)) at the first omitted j≥2. For d≥Q use the original block bound O((1+r²log² d)d^(−r)), then sum by comparison with r²Q^(−r)·Σ_(d≥Q)(1+log²d)(Q/d)² for r≥2. This also gives the separate leading polynomial at any first surviving scale.

## 2. Normal convergence away from the poles

For one base q and polynomial P of degree e, Σ_(r≥2)P(r)(z/q)^r is rational in z, by using z∂_z on the geometric series. If a_e is its leading coefficient, its leading pole term is a_e e!·(1−z/q)^(−e−1). None of these coefficients vanishes.

Here is a uniform argument permitting all the individual rational functions to be summed. On |z|≤R, separate the finitely many q≤10 max(1,R). For the other bases use |z/q|^r≤R²q^(−2)10^(−r+2). At fixed r, the sum over all q of q^(−2)|P_q(r)| is O((1+r²)e^r): the first level is bounded by summing its degree-at-most-two terms against d^(−2), and the higher levels contribute at most

    Σ_(d≥2,k≥1) [exp(x_(d,k))−1−x_(d,k)],
    x_(d,k)=(r log d+log k)/(d² k).

Here x_(d,k)≤r+1, and Σ_(d,k)x_(d,k)²=O(1+r²) by product comparison, giving the claimed bound by the Taylor inequality. Consequently the tail is uniformly and absolutely convergent on the whole disk, by summing 10^(−r)(1+r²)e^r. Near a marked pole all other rational terms and the analytic tail are holomorphic, so the stated pole survives. On the original convergence disk |z|<2 the expanded sum agrees with the defining power series. This establishes the meromorphic continuation and exact pole list.

## 3. An exact budget for signed shifts

Write E for the shift r↦r+1. A filter built from finitely many shifts has a polynomial F(E)=Σ_ℓ w_ℓE^ℓ with F(1)=1, so it fixes the constant C. On a block λ^r P(r), λ=1/q, its action is λ^rF(λE)P(r). If F has a root at λ of multiplicity m, then F(λE) factors as λ^m(E−1)^m U(λE) with U(λ)≠0. The operator U(λE) preserves the degree and multiplies the leading coefficient by U(λ). Each first difference lowers a nonconstant polynomial's degree by one with a nonzero leading coefficient. Thus the block is annihilated **if and only if** m≥deg P+1.

As distinct scales are strictly ordered, the first surviving block dominates every slower-sized remainder; no polynomial at a larger base can cancel it asymptotically. It follows that the normalized consecutive filter

    F_X(z) = ∏_(q≤X) ((qz−1)/(q−1))^order(q)

kills exactly the desired initial scales, and its error has exactly the next exponential base with its original polynomial degree. Its degree is D(X)=Σ_(q≤X)order(q); all D(X)+1 coefficients are nonzero and alternate in sign. No sparser set of nonconsecutive shifts can succeed: a real polynomial with L nonzero monomials has, by Descartes' rule of signs, at most L−1 positive roots counted with multiplicity. Thus L≥D(X)+1. More precisely minimal support forces the nonzero weights to alternate. If all weights are nonnegative, F(1/2)>0, so even the r²2^(−r) leading term survives.

For example eliminating the scales 2,3,4 takes exactly nine weights, namely the coefficients of

    F_4(z) = (2z−1)³(3z−1)²(4z−1)³ / 108.

Here F_4(1/5)=5^(−8); thus the resulting leading error is (log 5 log 2)/5⁸ · r 5^(−r). There is a simple size law: D(X)=14X/π²+O(sqrt(X)). The j=1 part uses the elementary even/odd squarefree densities 2/π² and 4/π², each with O(sqrt(X)) count error by Möbius inversion; j=2 adds O(sqrt(X)), and j≥3 adds O(X^(1/3)log²X)=O(sqrt(X)). To obtain the parity densities, count odd squarefree numbers with the odd Möbius sum (main factor ½∏_(p odd)(1−p⁻²)=4/π²), and use even squarefree n=2m with m odd squarefree. No prime-zero location assumption enters this filter.

## Exact replay and archive controls

~~~js
let p=[1n];
for(const q of [2n,2n,2n,3n,3n,4n,4n,4n]){
  const np=Array(p.length+1).fill(0n);
  p.forEach((v,j)=>{np[j]-=v;np[j+1]+=q*v;});
  p=np;
}
const facEval=(p,q)=>p.reduce((s,c,j)=>s+c*q**BigInt(p.length-1-j),0n);
if(p.length!==9||p.some((v,j)=>v===0n||(v>0n)!==(j%2===0)))throw Error("weights");
if(facEval(p,1n)!==108n||[2n,3n,4n].some(q=>facEval(p,q)!==0n)
   ||facEval(p,5n)!==108n)throw Error("normalized evaluations");
for(const [q,m] of [[2n,3],[3n,2],[4n,3]]){
  let np=p;
  for(let j=0;j<m;j++){
    if(facEval(np,q)!==0n)throw Error("multiplicity");
    np=np.slice(1).map((v,k)=>BigInt(k+1)*v);
  }
  if(facEval(np,q)===0n)throw Error("excess multiplicity");
}
~~~

- The [Pólya capacity bound](https://github.com/eliottcassidy2000/math/commit/a7fe343f393826b3c8235fb3b1c8395db5cedbb8) cautions that an optimum is only as broad as the class constrained. Here optimality covers finite fixed linear shift filters, not nonlinear estimators or r-dependent weights.
- The [Clebsch cut-space comparison](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143) makes different constraints visible in different coordinates. Factor coordinates give the exact order of vanishing; expanded weights expose the sign obstruction.
- The [collinear pure-power spline branch](https://github.com/eliottcassidy2000/math/commit/9d9bd1c6c12494086a3d25280c50165ba20ea276) suggests isolating the first surviving block. Here the squarefree-power labels guarantee that it cannot be canceled by a different Taylor/Möbius pair.
