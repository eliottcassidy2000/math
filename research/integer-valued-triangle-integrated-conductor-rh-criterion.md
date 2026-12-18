# A discrete RH criterion from the integrated maximal carry conductor

The [sharp prime-power degree theorem](https://github.com/eliottcassidy2000/math/blob/188fa08c3a66bf14490dbf40f60b885e5b917607/research/integer-valued-triangle-sharp-all-prime-power-conductor-degrees.md) and [Euler's maximal conductor budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/73ef3ec96f73f225fee7904e7d3e0508dc827500/sources/integer-valued-triangle-maximal-conductor-degree-budget.md) give a new one-sided formulation in the polynomial degree variable. Write C_d for the maximal stabilized conductor at degree at most d. Then

    RH  iff  sum_{1≤j<d} log C_j ≤ d²/2 for every sufficiently large integer d.

Equivalently the cumulative product of the maximal carry conductors through degree d−1 is at most exp(d²/2) eventually. This is a reformulation, **not an RH proof**. The strict margin on RH comes from the genuine delay in acquiring the second conductor digit, not from a hand-added zero-free assumption.

## The all-layer spectral dictionary

Put d_e(p)=p^(e−1)[1+e(p−1)] and Γ(x)=log C_floor(x). Define its Dirichlet series of jumps Z_C(s)=sum_{p,e≥1} (log p)d_e(p)^(−s) for Re(s)>1. Writing D(s)=−ζ′(s)/ζ(s), one has

    Z_C(s) = H(s) + sum_{k≥1} a_k(s) D(ks),
    a_k(s) = sum_{e|k} μ(k/e)e^(−s) = k^(−s) product_{p|k}(1−p^s),

where H is holomorphic in Re(s)>0, and the dilated series converges normally there away from its locally finite pole set. Here e in e^(−s) in the divisor sum is the integer divisor, not Euler’s constant.

Indeed replacing d_e(p) by e p^e changes each complex term on a fixed compact set by O_K((log p)p^(−e Re(s)−1)e^(−Re(s))). Summing gives H. Now use the ordinary Euler-product identity D(w)=sum_{m≥1}P(mw) with P(w)=sum_p(log p)p^(−w), and its Möbius inverse in Re(w)>1; regrouping gives the claimed coefficients. The tail over k is exponentially small on each right-half-plane compact set. In particular, on Re(s)>1/2, Z_C(s) has exactly the poles of D(s) there, with the same principal parts. On the positive real axis it has a simple pole at every s=1/k of residue a_k(1/k)/k; other terms have no real singularity there because ζ has no zeros on the positive real interval (use the alternating eta series below 1). The second pole is therefore present with a strictly negative residue.

There is also a direct sharp bookkeeping expression:

    Γ(x) = sum_{e≥1} θ((x/e)^(1/e)) + O(log x log log x).

For each exponent the true degree cutoff places the prime threshold between (x/e)^(1/e) and that quantity plus one: e(p−1)^e < d_e(p) ≤ e p^e for p≥2. Thus at most one boundary integer per layer changes, contributing at most log((x/e)^(1/e)+1); only O(log x) layers occur. In particular Euler's second-layer estimate gives
Γ(x)=ψ(x)−(1−1/√2)√x+o(√x) unconditionally.

## Sign on RH

Define B(x)=sum_{p,e}(x−d_e(p))_+ log p = integral from 1 to x of Γ(u) du. At integer d this is exactly sum_{1≤j<d} log C_j, since every jump degree is an integer. Integrating the [von Mangoldt explicit formula](https://dlmf.nist.gov/25.16.E2) in its first Riesz-mean form gives

    integral_1^x ψ(u)du = x²/2 − sum_ρ x^(ρ+1)/[ρ(ρ+1)] + O(x).

The integrated zero sum is absolutely convergent (multiplicities included), as is also obtained by applying Perron with kernel 1/[s(s+1)]. On RH, |ρ+1|≥|ρ| and the Hadamard product for the completed ξ function gives

    sum_ρ |ρ|^(−2) = sum_ρ 1/[ρ(1−ρ)] = 2+γ−log(4π) < 0.047.

For clarity, the middle sum is ξ′(1)/ξ(1)−ξ′(0)/ξ(0). The functional equation makes it 2ξ′(1)/ξ(1), and differentiating ξ(s)=s(s−1)π^(−s/2)Γ(s/2)ζ(s)/2 at 1 gives the constant displayed. The product identity is absolutely convergent after the subtraction; see [DLMF's zeta product](https://dlmf.nist.gov/25.2#iv).

Integrating the conductor deficit therefore yields

    x²/2 − B(x)
      = (2/3)(1−1/√2)x^(3/2)
        + sum_ρ x^(ρ+1)/[ρ(ρ+1)] + o(x^(3/2)).

The positive coefficient is about 0.19526, safely greater than the full possible zero contribution. On RH the left side is, for example, ≥0.14 x^(3/2) eventually. The asymptotic deficit of Euler is critical: plain PNT at the full degree scale would not justify the sign.

## Converse: use only the integer degrees

Suppose the claimed inequality holds eventually at integers, and put E(x)=x²/2−B(x). Between n and n+1, B is affine and E is its linear endpoint interpolant minus (x−n)(n+1−x)/2. Thus E(x)+1/8 is eventually nonnegative for all reals. The added constant does not affect any singularity in Re(s)>1/2 of its Mellin integral. For Re(s)>1, direct summation gives

    integral_1^∞ E(x)x^(−s−2) dx
       = 1/[2(s−1)] − Z_C(s)/[s(s+1)].

At s=1 the principal parts cancel. The right side is holomorphic at every real s>1/2, but has a genuine pole at every nonreal zeta zero with Re(s)>1/2. If such a zero exists, the Mellin integral of the eventual nonnegative tail has an abscissa of convergence σ_c>1/2. By Landau's nonnegative-transform argument the real point σ_c must be singular: expand the transform at a real point of convergence toward smaller s; its alternating Taylor coefficients are nonnegative moments, so convergence of the resulting series past σ_c would, by monotone convergence, give convergence of the integral there. Finite initial intervals contribute entire functions. The contradiction excludes every zero to the right of 1/2. [Symmetry of the zeta zeros](https://dlmf.nist.gov/25.10.i) then gives RH.

The same proof shows exactly why the degree sign is a test rather than a consequence of local Smith positivity. The coefficient-dilation terms cannot cancel any zero in the open half-plane to the right of 1/2.

## Archive transfers

- [Prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md): use a conserved first layer and retain the signed correction before averaging. The prime labels are unchanged; it is the degree of their next appearance that moves.
- [The radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): the dilates ks are the exact layers of the spectral decomposition, and the first band is protected from the others in Re(s)>1/2.
- [Residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): retain the ordered price of each additional conductor digit, not just the set of primes. Summing supports alone would erase the whole square-root margin.

Small-degree replay (illustration only, not proof of the eventual sign):

```js
const B=4096,prime=[];for(let p=2;p<=B;p++)if(prime.every(q=>q*q>p||p%q))prime.push(p);
const gamma=new Float64Array(B+1),psi=new Float64Array(B+1);
for(const p of prime)for(let q=p,e=1;q<=B;q*=p,e++){
 psi[q]+=Math.log(p);
 const d=q/p*(1+e*(p-1));if(d<=B)gamma[d]+=Math.log(p);
}
const result=[];let a=0,b=0,area=0;
for(let d=1;d<=B;d++){
 area+=a;a+=gamma[d];b+=psi[d];
 if(a>b+1e-8)throw Error('divisibility bound');
 if([16,64,256,1024,4096].includes(d))result.push([d,d*d/2-area,b-a]);
}
console.log(result);
console.log({bias:2/3*(1-1/Math.sqrt(2)),norm:2+0.5772156649015329-Math.log(4*Math.PI)});
```
