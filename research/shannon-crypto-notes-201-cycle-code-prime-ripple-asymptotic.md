# Exact modular ripple scale of the complete-graph cycle code

Circular pass 30/223. [Source 201](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000201-delsarte-lp-limit): read intro, short-distance erasure, forced ripples, primes argument and frequency-bias lemma. The source's true-code obstruction requires distance biases modulo arbitrarily large odd primes to decay. Here an exact MacWilliams-side computation for the tournament score-fiber code exhibits a sharp 3 versus 5 transition. This is not an improvement of the general Delsarte rate bound.

Let X be uniform on any nonempty affine score-parity fiber in F₂^E, E=binom(n,2), and w=wt X. Its Fourier at an odd root ζ is
```
E ζ^w = Σ_{b∈cut space} (-1)^(b·x₀) u^(E−wt b) v^wt b,
u=(1+ζ)/2, v=(1−ζ)/2,
```
where x₀ represents the affine fiber. This is the standard character expansion of the affine indicator, with normalizing factor cancelling exactly; cut weights are k(n−k), each cut counted twice by its two shores. In the zero-boundary fiber, the formula becomes (1/2)Σ_k C(n,k)u^(E−k(n−k))v^k(n−k). Since differences of independent uniform codewords return to the zero fiber, this also gives its distance distribution.

## p≥5: uniformly sharp binomial ripple
For fixed odd p≥5, ζ=e^(2πi/p), r=cos(π/p)>1/√2. At frequencies ±1 the zero cut dominates. To prove it, write τ=|v/u|<1. The nonzero cuts' relative total magnitudes are at most Σ_(k=1..floor(n/2)) C(n,k)τ^(kn/2)=O(nτ^(n/2)). Thus Eζ^w = u^E(1+o(1)), uniformly over all score-parity fibers, and similarly for −1.

Every other nontrivial frequency with |u|≥|v| has strictly smaller |u| than r, and is exponentially smaller than r^E by the same bound (at equality |u|=|v| the factor at most 2^n suffices). For |v|>|u|, maximum cut weight floor(n²/4)=E/2+O(n) gives upper bound 2^n (|uv|)^(E/2) exp(O_p(n)) ≤2^(−E/2) exp(O_p(n)), since |uv|≤1/2. Again negligible relative to r^E.

By Fourier inversion, the exact TV asymptotic is
```
TV(w mod p, uniform) = (c_p+o(1)) cos(π/p)^E,
c_p=(1/p) Σ_(a=0..p−1) |cos(2πa/p)|.
```
Indeed the two leading frequencies contribute 2u^E e^(−2πia/p) in real part, and the absolute-cosine sum is invariant under the extra phase π E/p, since 2 is invertible mod odd p and absolute cosine has period π. This holds uniformly over all affine shifts. The leading modular residue bias is EXACTLY the binomial scale even after the full named cut quotient.

## p=3: central cuts instead of the empty cut (zero-boundary fiber)
Take ζ=e^(2πi/3). Then u=(1/2)e^(iπ/3), z=v/u=−i√3. Put M=floor(n²/4) and b=floor(n/2). Normalize the above sum by (1/2)u^E z^M C(n,b). If n=2b even, the normalized sum tends to Θ_e=Σ_(j∈Z) z^(−j²). If n=2b+1 odd, it tends to Θ_o=Σ_(j∈Z) z^(−j(j−1)). This follows from k=b+j, since the binomial ratios tend to 1 for fixed j, are at most 1, and the powers provide a summable majorant. Both constants are nonzero: the first has positive real contribution from all even j and positive imaginary contribution from all odd j; the second has two leading terms 1+1 and remaining absolute sum at most 2Σ_(r≥1) 3^(−r(r+1)/2)<1. 
Consequently the exact Fourier magnitude is asymptotic to (|Θ_{parity}|/2)·C(n,b)·2^(−E)·3^(M/2). For any distribution on F₃, total variation from uniform lies between half and one times the magnitude of its unique conjugate pair of nontrivial Fourier coefficients (direct Fourier inversion and triangle inequality). Thus
```
lim (1/E) log TV = log(3^(1/4)/2).
```
At p3 the balanced-cut register is decisive; at every prime ≥5 the empty-cut term is decisive. This is a literal modular phase transition in the tournament distance code, not an assertion about primes themselves. The coding family has minimum distance three, so this does not resolve fixed-relative-distance rate optimization.

Three past roots:
- [collatz-exact-multiple-field-clock-partition-degree.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-exact-multiple-field-clock-partition-degree.md)
- [collatz-forward-chord-slope-prime-veto-independent-of-rival.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-forward-chord-slope-prime-veto-independent-of-rival.md)
- [collatz-first-exit-packets-reciprocal-charging.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-exit-packets-reciprocal-charging.md)
Coprime field clocks: root frequencies are explicitly separated instead of aggregating a ripple. Forward chord veto: the single prime can distinguish an entire coarse family, but only after retaining its own Fourier mode. First-exit packet: count whole balanced cuts by a single centered coordinate j, with exact binomial mass and no double counting complement shores. Compare our prior exact [score parity farthest class](https://github.com/eliottcassidy2000/math/commit/6b7fabb34fdee838ede3221ba1a7ef9d69771d46), where the same balanced-cut maximum governs extremal switching. Here it governs a genuine asymptotic modular Fourier rate.
