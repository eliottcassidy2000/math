# An anchored prime-character tape differs polynomially from every sublinear-period template

**Unconditional.** Let χ be any fixed nonprincipal Dirichlet character. Let p_i be the primes in increasing order, omitting the finitely many primes dividing its modulus. Put β=sup Re ρ over its primitive L-function's nontrivial zeros. For each fixed θ<1 and each fixed 0<κ<β, for all sufficiently large N the first N symbols χ(p_i) disagree at more than N^κ indices with **every** template of period Q≤N^θ taking values in the same alphabet. In particular for every κ<1/2 this holds without knowing any zero locations. The result is about prime-index Hamming distance, not about prime pair biases, not a numerical cutoff, and not by itself an error bound on half-gap parity.

The proof extends the [de-drifted spectral filter for the mod-four tape](https://github.com/eliottcassidy2000/math/blob/170169272f3a012b04ff6f5be20c6cb1aeaf0b86/research/gilbreath_unconditional_power_mismatch_spectral_filter_20261214.md). Here the key is to de-drift the *template* without assuming its first period agrees with the actual prime word. The other input for the original Gilbreath application is [Maynard's short-interval marker, transferred to the height-five bridge](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md).

## 1. Comparison with an imperfect periodic template

Let t_i be a Q-periodic candidate differing at most K≤N^κ times, and m its period mean. Let S(n)=sum_{i≤n}χ(p_i) for n≤N. Periodicity gives sum_{i≤N}t_i=mN+O(Q), and comparison with the actual tape costs ≤2K. Therefore m=o(1), uniformly in every such template, by the prime number theorem in the fixed reduced residue classes. This remains true if the errors outnumber the symbols in the *first* period.

For n≤N, write r=n mod Q. Comparing the template first at n and then at r gives
```
S(n)−mn = S(r)−mr + O(K).
```
Also |m|Q≤|S(Q)|+2K by comparison at exactly Q. The standard character explicit formula gives S(j)≪_η (j+1)^(β+η) for each η>0: apply the truncated formula to ψ with cutoff comparable to x, use the zero count, remove higher powers (β≥1/2 by functional-equation symmetry), and apply ordinary PNT and Abel summation to change from x to rank. At β=1 the bound is trivial. Combining,
```
|S(n)−mn| ≪_η Q^(β+η)+K+1
```
uniformly up to N.

Choose fixed exponents u_-,u_+ with max(θ,κ/β)<u_-<u_+<1. For sufficiently small η, partial summation on physical x up to N^(u_+) bounds
```
Θ(x) = θ(x,χ) − m θ_coprime(x)
```
by O((N^(θ(β+η))+N^κ+1) log N). Primes dividing the fixed modulus can be removed from the primitive character race or the ordinary prime count with O(1) change in these weighted prime sums. Thus on y=log x∈[u_- log N,u_+ log N], the normalized e^(−βy)Θ(e^y) is uniformly exponentially small in log N. This uses the rank statement only at indices at most N, which includes all x in this numerical range. The center a of the y-window grows proportionally to log N and its width is proportional to a.

## 2. Isolating a nonzero Dirichlet contribution

For β>1/2, replace the θ functions by their ψ counterparts: after normalization the prime-power correction is O((1+y)^2 exp(−(β−1/2)y)). Choose a fixed actual zero ρ_0=β_0+iγ_0 of L(s,χ_primitive) with β−β_0>0 as small as desired, or zero loss if the supremum is attained. Take an even smooth probability density φ supported on [−1,1] and convolve k= floor(ca) copies, with fixed small c so the support stays inside the y-window after centering. Its Laplace transform L(z)^k is at least one for real z. On |Re z|≤1, L(z) decays faster than every fixed inverse power of Im z by integration by parts.

With z=ρ−β−iγ_0, annihilate the ordinary-prime pole and every nearby zero except the chosen exponent using a fixed polynomial F in z, applied as F(−∂) to the bump before multiplying by exp(−iγ_0 t). For high frequencies keep one factor L(z) for summability against F and the zero count, and bound the rest by exp(−Bk). Choose the fixed frequency threshold large enough that Bc>4. This controls the tail even for auxiliary zeta zeros to the right of β. Each required derivative of the bump has uniformly bounded L1 norm (put the derivatives on one factor), so the tested actual race is exponentially small. But the surviving term has size at least a fixed constant times exp(−(β−β_0)a): the coefficient is (−mult_χ(ρ_0)+m mult_ζ(ρ_0))/ρ_0, which stays nonzero because m=o(1). The constant/trivial-zero contributions decay at a fixed exponential rate and the chosen β_0 can be made close enough to β. This contradicts the exponential upper bound. This is the compact convolution argument in the cited proof; the only new quantitative input there is the template error bound of §1.

At β=1/2 choose instead any **nonreal** zero ρ_0 on that line (there are infinitely many nontrivial zeros). Use the same filter and add a root at z=−iγ_0. On removing prime squares, the correction to the normalized θ race is, uniformly on this window, a constant plus o(1): the constant is −1 for the χ part if χ² is principal, zero otherwise, with the ordinary-prime contribution +m. This is the ordinary PNT in the fixed residue classes applied at exp(y/2). The added root kills that constant, since γ_0≠0. The coefficient of the chosen Dirichlet mode stays nonzero exactly as above, now without exponential loss. This covers nonreal χ and avoids using a central nonvanishing assertion. The argument does not require independence or simplicity of zeros.

The contradiction proves the uniform polynomial Hamming bound.

## 3. Exact implication and what does not transfer

For χ mod 4 a *perfect* P-periodic half-gap parity gives a character tape of period dividing 2P: each P-block multiplies the label by one common sign, so two blocks restore it. Taking K=0 immediately recovers first mismatch O_A(P^A) for each A>1 (choose θ strictly between 1/A and 1), and the cited fixed-height timing reduction rules out sufficiently late height-five wall arrivals without RH. The numerical cutoff is not made explicit by this argument.

For *imperfect* half-gap parity, one incorrect transition can reverse the inferred sign indefinitely, so the polynomial lower bound for sign edits does **not** transfer as a polynomial lower bound for gap-parity edits. On the exact character word this is a quantitative, error-tolerant strengthening of nonperiodicity, not a statement that its consecutive residues are independent. Compare the [exact shift mismatch](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md) for the zero-error Rule 90 interpretation.
