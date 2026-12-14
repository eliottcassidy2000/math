# The mod-four Riemann hypothesis excludes late height-five ancestry

**Conditional theorem.** Assume the Riemann hypothesis for the single primitive character χ modulo 4. Write b_i for the parity of the consecutive odd-prime half-gap at index i. Uniformly in positive shifts P, the first mismatch between b_i and b_(i+P) occurs by O(P (log(2P))^13). Hence, under that one Riemann hypothesis, height-five sources cannot reach orange on the prime-3 wall at any sufficiently large depth. This does not establish a numerical cutoff or settle the higher origin tiers or Gilbreath.

This is a different analytic route from [Littlewood's pair-bias condition](https://github.com/eliottcassidy2000/math/commit/5b16b2285e491bb144f79544a72868f9691a33ea): no hypothesis about consecutive-prime pairs and no independence hypothesis on zero ordinates is needed. The [dyadic mismatch test](https://github.com/eliottcassidy2000/abstract-structures/blob/1c742eda66fcd91759c2c600b1e818e1452ed1a5/cards/marked-ray-escape/gilbreath-dyadic-shift-first-mismatch.md), [period epochs](https://github.com/eliottcassidy2000/math/commit/4d5d9abfcad56657b0f736e6fb5b5728bce0ee7b), and [upper timing bound](https://github.com/eliottcassidy2000/math/commit/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6) supply the arithmetic application.

## 1. Periodicity would flatten the one-prime race

Let q_i be the ith odd prime, and put c_i=χ(q_i). Then c_(i+1)/c_i=(-1)^b_i. If an anchored prefix of b has period P, the corresponding c prefix has period Q=2P, whether one P-block preserves the sign or reverses it. Reindex at the first odd prime and write S(n)=sum_(i≤n)c_i. The RH for χ gives S(n)=O(sqrt(n) (log(2n))^2), by the standard character explicit formula, partial summation and q_n asymptotic to n log n.

Suppose the c prefix remains periodic through N=floor(Q(log Q)^13). With m=S(Q)/Q, division into full periods gives
```
S(n)=mn+O(sqrt(Q)(log Q)^2),   n≤N;
|m|=O(N^(-1/2)(log N)^2).
```
The residual uses the bound on each partial sum inside the first Q entries and on its portion of mQ. The slope bound follows by evaluating at N. Uniformly for n between Q(log Q)^6 and Q(log Q)^7, this forces |S(n)|sqrt(log n)/sqrt(n)=O((log Q)^(-1/2)). In numerical coordinates the normalized race E(x)=(log x)/sqrt(x) sum_(p≤x)χ(p) is therefore o(1) throughout the interval between the two endpoint primes, with an immaterial adjustment of one index at either end. Its logarithmic length is (1+o(1))log log Q by the prime number theorem.

## 2. Prime squares supply the nonzero mean on this window

Put Ψ(x,χ)=sum_(n≤x)Λ(n)χ(n), θχ(x)=sum_(p≤x)χ(p)log p. The integrated character explicit formula gives
```
∫_2^X Ψ(t,χ) t^(-3/2) dt = O(1).
```
One proof is Perron inversion for the integral: its kernel is X^(s−1/2)/(s(s−1/2)) against −L'/L(s,χ). Shift to Re s=−1/4, where the functional equation gives an integrable bound against the kernel. The pole of the kernel at 1/2 contributes a constant; L(1/2,χ)>0 since its alternating Dirichlet beta series has positive sum. Under RH the nontrivial-zero terms have bounded modulus and are absolutely summable with denominators |ρ(ρ−1/2)|, by the standard zero count. The pole at zero contributes O(X^(-1/2)), and no trivial zero lies in the moved strip. The usual sequence of horizontal contours avoiding zeros justifies the shift.

Odd prime squares contribute θ(sqrt(t))−log 2 to Ψ, while higher powers cost O(t^(1/3)log²t). The classical prime number theorem with its zero-free-region error at sqrt(t) is integrable after multiplication by t^(-3/2), once the main term sqrt(t) is subtracted. Thus for e(y)=e^(−y/2)θχ(e^y) we have
```
∫_(log 2)^Y (e(y)+1) dy = O(1).
```
This is the familiar square contribution to the [mod-four Chebyshev race](https://www-lmpa.univ-littoral.fr/~ldevin/Chebyshev_bias.pdf), here integrated for the exact window required by the periodicity argument. By partial summation,
```
E(e^y) = e(y) + y ∫_(log 2)^y e(v) e^(-(y-v)/2) v^(-2) dv.
```
The second term is O(1/y): replace e(v) by −1 plus the derivative of its bounded primitive after adding 1, then integrate that part by parts. For example split at y/2; on the first half the kernel decays exponentially, and on the second half its derivative and endpoint terms are O(y^(-2)) in total before the outer y factor. Consequently on the window of §1 the integral of E against d log x equals minus the window length plus O(1)+o(1). This contradicts the uniform o(1) forced by periodicity. Since the argument is uniform for large integer Q, periodic prefixes for shift P have length O(P(log(2P))^13).

## 3. Return to the Rule 90 wall

For a late height-five arrival, the last odd wall depth s is O_θ(N^θ) for every θ>7/12, and its following white block forces the anchored b prefix to have the dyadic period P just above s. For any fixed θ<1, the conditional mismatch then occurs by O(N^θ log^13 N)=o(N), contradicting that white block. The finite computations in the seminar remain finite; no claim is made that the implicit bound is inside the ranges tested.

Archive cross-links: the [equal Frobenius / different signed energy](https://github.com/eliottcassidy2000/math/commit/d2b3e3c8) distinction prompts looking at a signed real observable of the same parity word; the [eight-nine endpoint roles](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) suggest preserving the phase when passing from gaps to prime labels; [field/radix tournament tags](https://github.com/eliottcassidy2000/math/commit/17de71918c94054127340635a40dd78aac56e5e9) suggest allowing a sign flip over one period rather than silently dropping the bit. They are heuristic links, not inputs to the conditional proof.
