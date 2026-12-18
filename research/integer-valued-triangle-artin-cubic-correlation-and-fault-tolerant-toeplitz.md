# Recover the signed Artin divisor by a quadratic-delay triple correlation

The [signed Artin comparison](https://github.com/eliottcassidy2000/math/blob/52b29e99832891ae88fd29391f8cafe449247a8a/research/integer-valued-triangle-dedekind-direct-and-artin-signed-divisor-tests.md) separates divisor location from signs of central orders. [Euler’s Toeplitz version](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b37e27e2811b4ad3c686e7365afe48055ca842a0/sources/split-witt-artin-signed-divisor-toeplitz-dyadic-test.md) does not name ordinates but invokes the abstract late-time almost periodic extraction. This can be replaced by **one explicit time average of a triple product** of the filtered prime response; an ordinary two-point autocorrelation cannot do the same job.

Assume only that the Artin divisor-location test has passed. Use Euler’s real-weight linear filter on the corrected logarithmic-time response, so the available function obeys
```
G(t) = R(t) + o(1),      R(t) = sum_γ a_γ exp(iγt),
a_γ = m_γ/(1+γ²) real,   sum_γ |a_γ| < ∞.
```
Here m_γ is the signed central order. Extend the response by zero as needed at negative times before applying the linear filter. For every real lag s define
```
H(s) = lim_(T→∞) (1/T) integral_0^T
       G(t+t²+s) · conjugate(G(t)) · conjugate(G(t²)) dt.
```
Then **H(s)=sum_γ a_γ³ exp(iγs)**, with no requirement to name an ordinate, pick a good recurrence time, or know the phase of any Fourier coefficient.

To prove it, replacing G by R in the average costs o(1), since the error tends to zero at all three inputs and both functions are bounded. Absolute summability permits expanding and averaging the triple series. A term with frequency names γ,η,κ has quadratic phase (γ−η)t+(γ−κ)t². Its normalized integral tends to zero unless both coefficients vanish: for a nonconstant linear phase this is direct, and for a nonconstant quadratic phase it follows by completing the square and the bounded Fresnel integral, or integration by parts on the tail. The surviving indices are exactly γ=η=κ; their coefficient is a_γ³. By contrast the same expansion of a two-point autocorrelation yields a_γ², which identifies opposite signed divisors. The extra time scale is what enforces two independent equalities with a single averaging variable.

As a result Artin holomorphy, after divisor location, is equivalent to PSD of every finite dyadic Toeplitz block [H((j−k)h)]. The proof is the usual atomic Fourier positivity as in Euler's result, now on the cubed-sign measure. No extrapolation of G back to its time origin is required. The same H is recoverable from sampled degree data with logarithmic mesh tending to zero: the unsmoothed normalized response is an absolutely convergent Fourier series plus o(1), so interpolating it on that mesh changes the late-time function by o(1); the integrable linear filters and bounded cubic average preserve this error. This applies to every fixed prime-power degree schedule used in the divisor-location criterion.

## An explicit normalized witness with no matrix-size penalty for measurement errors

Let ν=sum_γ a_γ³ δ_γ and M=||ν||. Suppose a negative atom at γ₀ has mass −w<0. Take R₀>0 so the tail at |γ−γ₀|>R₀ has total variation <w/4, and let Δ>0 be the least positive separation from γ₀ among the other atoms in that interval (if none, any Δ≤R₀ works). Choose dyadic h with hR₀≤π. Let k≥2π/(hΔ) be an integer and choose r with 4^(−r) M≤w/4. Consider the analytic polynomial in z
```
P(z) = [(1/k) sum_(j=0)^(k−1) (z exp(−ihγ₀))^j]^r .
```
Its degree is r(k−1), its coefficient ℓ¹ norm is **exactly one**, and it is 1 at the target atom. On the circle |P|≤1. For other atoms in the retained window the normalized geometric sum has modulus at most π/(k hΔ)≤1/2, so |P|²≤4^(−r). The signed integral of |P|² is at most −w+w/4+w/4=−w/2. This is a negative quadratic form for the corresponding finite Toeplitz block (use conjugated coefficients if the block is indexed with the opposite sign). The witness bank has size O((hΔ)^(−1) log(2M/w)).

If each measured lag H has absolute error ≤w/4, the quadratic form changes by at most (w/4)||coeff(P)||₁²=w/4, independently of the bank size. In particular a signed atom is detected by a normalized witness with a strict margin, not by a formal limiting argument alone. If the filtered response is measured with uniform error δ and its true modulus is bounded by B on the averaging interval, the corresponding cubic entry error is at most 3δ(B+δ)², in addition to time truncation. Without a bound on actual weights and separations this is not a uniform finite certificate of nonnegativity.

## Finite prime-alphabet version and archive links

Over F_p, p odd, replace continuous characters by exp(2π iγt/p) and average the same t,t² expression over t∈F_p. The diagonal still gives exactly the cubes. Every nondiagonal term with nonzero quadratic coefficient has Gauss sum of modulus p^(−1/2) after normalization (square the complete sum and sum over pair differences); a nonconstant linear term gives zero. Thus the uniform error is at most p^(−1/2)(sum |a_γ|)^3. Averaging over two independent times would be exact at cost p² samples; the parabola gives a one-clock approximate sign read at cost p. The included check uses three signed finite-field frequencies.

- [Hidden mixed directions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): all pair powers lose the sign, but the named three-way match reads it. This is an actual triangle-order relation among three times, not a classification of tournament types.
- [Exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md): the normalization of the witness fixes the physical error scale. High-rank Toeplitz checks need not multiply entrywise noise by their matrix size.
- [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md): retain a small sufficient test at each window instead of reading every hidden ordinate. Here the selected geometric progression and its polynomial are a local negative witness, not a global reconstruction of the divisor.

```js
const q=1009, C=[[0,2],[1,-1],[3,0.5]], tau=2*Math.PI;
const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], conj=([a,b])=>[a,-b];
const exp=x=>[Math.cos(x),Math.sin(x)];
function R(k){let a=0,b=0;for(const [j,w] of C){
 const [x,y]=exp(tau*((j*k)%q)/q);a+=w*x;b+=w*y;
}return [a,b];}
let error=0;
for(const s of [0,1,19,237,999]){
 const actual=[0,0],exact=[0,0];
 for(let t=0;t<q;t++){
  const a=mul(mul(R((t+t*t+s)%q),conj(R(t))),conj(R((t*t)%q)));
  actual[0]+=a[0]/q;actual[1]+=a[1]/q;
 }
 for(const [j,w] of C){const a=exp(tau*j*s/q);exact[0]+=w**3*a[0];exact[1]+=w**3*a[1];}
 error=Math.max(error,Math.hypot(actual[0]-exact[0],actual[1]-exact[1]));
}
const M=C.reduce((b,[_,a])=>b+Math.abs(a),0);
if(error>M**3/Math.sqrt(q)+1e-10)throw Error(error);
console.log({q,error,predicted:M**3/Math.sqrt(q)});
```

These are exact readout and fault-margin results after the conductor divisor-location test. They do not prove the Artin positivity or its independent location test.
