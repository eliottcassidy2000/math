# One real conductor sign detects Dirichlet GRH, including real zeros

[Euler’s four signed tests](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e4be64019efe9e511c9edd1f738365ad7bc439c/sources/integer-valued-triangle-dirichlet-grh-four-signed-conductor-tests.md) reduce Dirichlet GRH to the same polynomial degree clock as the [sparse untwisted criterion](https://github.com/eliottcassidy2000/math/blob/a0042bb05d4cb4af9138869d42fd69cf5374fa46/research/integer-valued-triangle-arbitrary-power-sampled-rh-criterion.md). In fact **only one lower sign for the real part is necessary**, even for nonreal characters. The real-axis exception in the Landau argument is disposed of by the sign of its residue, not by assuming there are no exceptional zeros.

Let d_e(p)=p^(e−1)[1+e(p−1)]. Write B_χ(x)=sum_{p,e} χ(p)^e log(p)(x−d_e(p))_+ and take the positive second-digit rail

    U(x) = sum_p log(p)(x−d₂(p))_+.

Its size is U(x)~2x^(3/2)/(3√2). This is Euler's delayed second layer integrated, namely the prime number theorem at the square-root boundary. Fix any increasing grid with gaps O(x^α log^A x), α<1, so prime m-th powers for any fixed m are allowed by the earlier result. For a primitive nonprincipal character χ modulo q the following is equivalent to GRH for L(s,χ):

    Re B_χ(x) + ceil(12(log q+10)) U(x) ≥ 0
    at every sufficiently large sampled degree x.

The coefficient is deliberately generous and explicit; the bias contains only actual second conductor knots. For real χ at integer x it is one comparison of integer prime products, since every exponent in the logarithm is integral.

## Why projecting to the real part suffices

Put D_χ(s)=−L′(s,χ)/L(s,χ). In Re(s)>1/2 the jump transform of B_χ differs from D_χ only by a holomorphic digital delay, since the e=1 terms coincide and the delayed e≥2 jumps converge absolutely there. The first Mellin integral introduces 1/[s(s+1)]. For the real-valued function Re B_χ, the analytic continuation must use the average of the χ and conjugate-character transforms, **not** the pointwise real part of a complex analytic function. Thus its protected band is

    [D_χ(s)+D_conj(χ)(s)] / [2s(s+1)].

Every off-line zero of χ gives a genuine pole; if it is also a zero of the conjugate character, the multiplicities **add**. At a real pole σ>1/2 the residue is strictly negative, equal to −(m_χ+m_conj χ)/(2σ(σ+1)). The bias U has no poles in this half-plane.

Now start at a zero-free bound β=1. If both characters have no zeros right of β≥1/2, truncated Dirichlet explicit formulas yield a derivative bound O_q(x^β log²x) for Re B_χ, and the derivative of U is O(√x). This is the [same feedback estimate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3e4be64019efe9e511c9edd1f738365ad7bc439c/sources/integer-valued-triangle-dirichlet-grh-four-signed-conductor-tests.md) as in the four-signed setting; conjugate characters have reflected ordinates and the same bound. If the one sign passes at the sampled left endpoints, adding a positive O(x^(β+α) log^(A+2)x) correction makes the entire tail nonnegative. This correction is holomorphic in the Mellin half-plane Re(s)>γ=max(1/2,β+α−1). A pole there would force the real abscissa σ_c>γ to be a singularity by Landau's theorem. But any such real singularity is a simple pole with **negative** residue, which makes the real transform tend to −∞ as s decreases to σ_c. The nonnegative tail has a nonnegative transform on that interval. This contradiction bootstraps β down to 1/2. The [completed functional equation](https://dlmf.nist.gov/25.15.i) then excludes zeros to the left of 1/2 as usual. Real exceptional zeros, if present, are caught by the lower sign.

## Conditional margin with an explicit coefficient

Under GRH, [the integrated Dirichlet explicit formula](https://ramare-olivier.github.io/Maths/PsiTilde-12-5EM.pdf) gives B_χ(x)=−sum_{ρ_χ} x^(ρ+1)/[ρ(ρ+1)]+O_q(x log²(2x))+O(x^(3/2)), the last discrepancy coming from the delayed prime powers. Unconditionally the latter is at most the integrated unweighted delay, eventually less than x^(3/2) by the prime number theorem at the delayed second layer.

For an explicit zero coefficient, put Λ_χ(s)=(q/π)^((s+a)/2)Γ((s+a)/2)L(s,χ), with a the parity. For s=2 the completed Hadamard product of Λ_χΛ_conj(χ) and its symmetry around 1/2 give

    sum_{ρ_χ} Re 1/(2−ρ) = Re Λ'_χ(2)/Λ_χ(2).

For example subtract the product log derivatives at 2 and −1, then reflect the second zero terms and divide by two; the two conjugate zero multisets have identical real sums. Under GRH, |ρ(ρ+1)|^(−1)≤|ρ|^(−2)≤6 Re 1/(2−ρ). At s=2 the log derivative of Λ_χ is bounded above in real part by (log q)/2+2.5, using the gamma logarithmic derivative at 1 or 3/2 and |L'_χ/L_χ(2)|≤sum_{n≥2} (log n)/n²<2. Thus eventually |B_χ(x)|≤(3 log q+17)x^(3/2). Since U(x)>x^(3/2)/3 eventually, the displayed coefficient gives a strict positive margin. The test does not presuppose the central zero multiplicity.

## A single integral class-one test for all characters modulo q

For a fixed q, sum the nonprincipal character tests before taking the sign. Fourier orthogonality gives the real integer contrast

    R_q(x) = sum_{p∤q,e} [φ(q)·1_{p^e≡1 mod q}−1] log(p)(x−d_e(p))_+.

At every real zero of any constituent the Mellin residue is again negative, and at any shared off-line zero all multiplicities add. Imprimitive Euler factors contribute no poles in Re(s)>1/2 and removing their finitely many prime rails changes an integrated sum by O_q(x log(2x)). The previous bootstrap applies simultaneously, using the worst zero-free bound of the finitely many primitive constituents. Therefore GRH for **all primitive nonprincipal characters of conductor dividing q** is equivalent to the single eventual sampled inequality

    R_q(x) + ceil(12(φ(q)−1)(log q+10)) U(x) ≥ 0.

The primitive conductors are ≤q, so the same explicit conditional margin works after summation. Moduli with no nonprincipal character give the vacuous test. Only the class 1 bias versus all reduced classes is read; an arbitrary residue class would instead insert complex character weights and lose the residue-sign protection. No principal zeta zero is tested by this nonprincipal sum; ordinary RH has its separate [untwisted conductor test](https://github.com/eliottcassidy2000/math/blob/9a0d16bb7c720207c112af688d6e7c4b4e5bafeb/research/integer-valued-triangle-integrated-conductor-rh-criterion.md).

## Archive transfers

- [Prime-ending flow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) removes one reference report by exact conservation. The class-one character sum is the analogous fixed projection, consisting of genuinely nonnegative character weights before collapsing the real spectral data.
- [Exact vs noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): design the test at the layer where cancellation is physically possible. Real conjugation here averages two analytic transforms whose pole residues do not cancel; pointwise real parts of analytic continuations would not supply this argument.
- [Radial band filter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/radial-band-filter/README.md): carry the sign of the first protected pole when collapsing multiple spectral channels, rather than insisting on recovering both components of the whole flow.

The replay checks the integral class-one collapse in modulus five; it does not prove any eventual sign.

```js
const X=2048;
const primes=[];for(let p=2;p<=X;p++)if(primes.every(q=>q*q>p||p%q))primes.push(p);
const coord=new Map([[1,0],[2,1],[4,2],[3,3]]);
const cos=[1,0,-1,0];
const A=[0,0,0];let R=0,U=0;
for(const p of primes)for(let e=1,q=p;q<=X;e++,q*=p){
 const d=q/p*(1+e*(p-1));if(d>X)continue;
 const m=(X-d)*Math.log(p);if(e===2)U+=m;if(p===5)continue;
 R+=m*(4*Number(q%5===1)-1);
 for(let j=1;j<=3;j++)A[j-1]+=m*cos[j*e*coord.get(p%5)%4];
}
const T=A.reduce((x,y)=>x+y,0);if(Math.abs(R-T)>1e-6)throw Error('Fourier check');
console.log({X,allNonprincipalRe:A,classOneContrast:R,secondRail:U});
```
