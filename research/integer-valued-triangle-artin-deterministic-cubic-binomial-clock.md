# Three deterministic binomial clocks eliminate every fixed cubic alias

[Euler’s random-slope binomial clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b188241d8145285ed2688bbd3bb6d36f0409ac82/sources/split-witt-artin-random-linear-clock-binomial-exponential.md) gives exponential suppression almost surely for any fixed finite spectrum. A third **fixed algebraic increment** removes the exceptional spectra entirely. It gives deterministic exp(−cN) rejection, with the same maximum input time N+|s| and an explicit frequency-window constant. The cost is a larger static measurement bank, not a single N-sample trajectory.

## The exact positive-weight average

Suppose the signed readout after divisor location is G(t)=sum_γ a_γ exp(iγt)+o(1), with real, absolutely summable a_γ. Put α=2^(1/3), β=α² and u=1/(2+α+β). Let X,Y,Z be three independent Bin(N,1/2) counts. Their expectation here is a **specified finite weighted sum**, not a random clock choice or Monte Carlo requirement. Set

    x = u(X+α Z),   y = u(Y+β Z).

Average G(x+y+s) conj G(x) conj G(y), with the product binomial weights. The last read has x+y≤N, and x and y both tend to infinity in probability. Hence the input o(1) contributes o(1) and every diagonal coefficient survives with weight one. For a frequency triple set ξ=γ−η and ζ=γ−κ. Its exact multiplier is

    b_N(uξ) · b_N(uζ) · b_N(u(αξ+βζ)),
    b_N(θ) = [(1+exp(iθ))/2]^N.

A full alias requires uξ/(2π)=k and uζ/(2π)=l integers, and αk+βl also integer. Rational independence of 1,α,α² forces k=l=0. Thus all nondiagonal triples decay exponentially on every fixed finite spectrum, with no exceptional slope choice. Absolute summability gives the cubic sign limit by finite cutoff. At least three increments are necessary *in this fixed product-of-binomial-increments architecture*: up to two linear arguments in two free real differences either have a nonzero common kernel or can be set to an arbitrary nonzero integer lattice phase by invertibility.

## Explicit Diophantine protection and its limit

Suppose all frequencies lie in [−R,R] and distinct ones are separated by at least Δ. For a nondiagonal triple, let δ be the maximum distance to the integers of the three arguments divided by 2π. Round the first two to k,l and the third to m. If k=l=0 then one of |ξ|,|ζ| is at least Δ, so δ≥uΔ/(2π). Otherwise

    |αk+βl−m| ≤ (1+α+β)δ.

The expression on the left is a nonzero algebraic integer in the cubic field Q(α). Its two other conjugates are O(1+R), because |k|,|l|,|m| are O(1+R). Its norm is a nonzero rational integer, so δ≳(1+R)^(-2). Combining cases and using |cos(πz)|≤exp(−c dist(z,Z)²) bounds the unmatched multiplier by

    exp[−c N min(Δ²,(1+R)^(-4))]

with an absolute constant for this fixed bank. Multiplying by the cube of the finite total spectral mass bounds the full finite-window alias term. The R exponent in this guarantee is genuinely realized in order by near-aliases of the **same bank**: among (H+1)² fractions αk+βl mod 1 in a box of integers there are two within O(H^(-2)) by pigeonhole. Subtract them and choose frequency differences making the first two phases exactly integral. The third lies within O(H^(-2)) of an alias at frequency radius O(H) and gives a product multiplier at least exp(−C N/H⁴) for large H. This is not a lower bound across other architectures.

## How many named physical reads?

The nominal triple sum has (N+1)³ terms but the inputs depend only on **(X,Z), (Y,Z), and (X+Y,Z)**, respectively. There are at most (N+1)(4N+3) distinct evaluation addresses across these three ports. Per fixed Z one may convolve the binomial-weighted X and Y arrays and then contract with the X+Y array; thus even the arithmetic can use O(N² log(2N)) operations in a standard FFT model, independent of the literal cubic enumeration.

For a read budget rather than exact exponentially small truncation error, restrict all three counts to distance w of N/2 and renormalize. The omitted probability is at most 6 exp(−2w²/N). For response magnitude ≤B, the change in the cubic average is at most 2B³ times that probability. The retained address count is O((w+1)²), so choosing w on the scale √[N log(6/ε)] gives O(N log(6/ε)) physical addresses at additional O(B³ ε) error (capped by the full bank). This is a separate tradeoff from the spectral rate. Unknown tails and input errors are not removed by binomial averaging; normalized weights are positive and preserve their usual absolute bounds.

## Three archive transfers

- [Marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): the two outer arrays remain named, while the third port only sees their sum. Keeping the common Z mark makes the cubically indexed sum a quadratic-size convolution bank.
- [Reciprocal exterior budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/reciprocal-exterior-budgets/README.md): the algebraic norm ties all three phase margins together. A small physical residual must pay the product of its two conjugate sizes in the same marked cubic field.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md): the third choice is not decorative redundancy. Two increment directions alone admit exact integer aliases somewhere; the cubic guard removes them through rational independence without looking at the spectrum.

The replay uses a pair that aliases exactly in the two original axes; only the deterministic cubic-axis multiplier rejects it.

```js
const alpha=Math.cbrt(2), beta=alpha**2, u=1/(2+alpha+beta), N=12;
const A=2*Math.PI/u,B=0;
const b=[2**(-N)];for(let i=0;i<N;i++)b.push(b[i]*(N-i)/(i+1));
const slow=[0,0];
for(let x=0;x<=N;x++)for(let y=0;y<=N;y++)for(let z=0;z<=N;z++){
 const f=u*(A*(x+alpha*z)+B*(y+beta*z)),w=b[x]*b[y]*b[z];
 slow[0]+=w*Math.cos(f);slow[1]+=w*Math.sin(f);
}
const phase=u*(alpha*A+beta*B),c=Math.cos(phase/2)**N;
const exact=[c*Math.cos(N*phase/2),c*Math.sin(N*phase/2)];
if(Math.hypot(slow[0]-exact[0],slow[1]-exact[1])>1e-10)throw Error('clock product');
console.log({N,aliasedFirstTwoAxes:1,thirdAxisMagnitude:Math.hypot(...exact),u});

```

This is a deterministic observation design for the signed Artin readout *after* divisor location. It does not prove Artin positivity, holomorphy, or GRH.
