# Quasipolynomial-length Collatz phase bank by geometric carry Fourier mixing

In the [bounded-cylinder connector theorem](https://github.com/eliottcassidy2000/math/commit/f74a75ff3ab88f7db832cf80e26a898a8b2c5d88), the q-residue bank of 10/01 blocks was filled after q−1 choices. Replace that elementary linear bound by a uniform **O(log² q) block count** for every odd q coprime to 3, without assuming q prime or a large multiplicative order.

Let q>1, b=ceil(log_3 q)+1 and ρ=cos(π/7)<1. It suffices to take
```
L = b ceil(log(2q)/(-log ρ)),
```
or the smaller of this and q−1. At the Fourier-length L the attainable carry distribution has all its point probabilities between 1/(2q) and 3/(2q). This is a finite signed-affine-word statement, not a statement about random actual Collatz integers.

## Proof

For L choices 10,01, the carry is C=Σ_i (1+ε_i) 3^(L−1−i)4^i, ε_i independent fair bits. Its normalized nonzero character t modulo q has absolute Fourier coefficient
```
prod_(i=0)^(L−1) |cos(π t 3^(L−1−i)4^i/q)|.
```
Use centered representatives e_i of t·3^(L−1−i)4^i modulo q; every e_i is nonzero because the multipliers are units. They obey 3 e_(i+1)≡4 e_i mod q. If consecutive representatives are both of magnitude <q/7, then |3e_(i+1)−4e_i|<q, so that congruence is the exact integer equality. If ALL b successive representatives were that small, induction would give e_(i+j)=4^j e_i/3^j and hence 3^(b−1)|e_i. Since 3^(b−1)≥q and 0<|e_i|<q/7, impossible. Consequently every block of b consecutive factors has at least one factor ≤ρ, while all others are ≤1. The nontrivial Fourier sum is bounded by (q−1)ρ^floor(L/b)<1/2. Fourier inversion gives the stated all-residue bounds. When selecting the smaller linear cover q−1, only surjectivity is claimed.

## Connector expense

Retain the exact original odd progression modulus 3^A q, h=1+v3(p), p=ord_q(2), P=2·3^(L+h+A−1). Now
```
lcm(p,P) ≤ 2 p 3^(L+A) ≤ 2 q 3^(L+A),
```
because the full 3-primary part of p divides P. The exponent e in the connector can be selected in a complete CRT period above a positivity threshold requiring at most O(L+h+A+1) steps: the finite carry and target r terms are bounded exponentially in those parameters. Thus the **additional time** of the physical connector is at most 3^A exp(O(log²(q+2))), uniformly in the starting terminal integer y. Its multiplicative height cost is at most exp(3^A exp(O(log²(q+2)))). These constants can still be enormous. For a fixed q, a forced parity prefix with h0 odd bits only replaces A by A+h0; therefore the proof has an explicit exponential cost in the number of odd prefix bits, even after the q-optimization.

This sharpens the conditional shadow/basin-exponent theorem by reducing the connector's q dependence from exponential to quasipolynomial in the number of steps, with no reliance on an unknown escape seed.

## Exact checks and source bridge

A direct attainable-residue dynamic program, updating C to 3C+4^i or 3C+2·4^i modulo q, checked all 1,666 moduli 5≤q≤5000 coprime to six, stopping once every residue appeared. All passed within the proved bound; 1,512 bounds improve on q−1. The largest observed ratio of first full-cover length to log₂q was at q=4825, length 31. The conspicuous slow family q=4^k+3^k for k=2,3,4,5,6 gives observed lengths 11,16,21,26,31; these are finite results only. Its ratio 4/3 has kth power −1 modulo q, suggesting an explicit signed-digit study. A universal O(log q) length remains open in this analysis.

The proof is the first-order rational-ratio counterpart of the [joint reversed-binary Fourier compiler](https://github.com/eliottcassidy2000/each-problem/commit/0808b1e7dbe4ea8e82c1cb940889d92f8831a08f): a short near-zero character run is impossible unless a forbidden integer divisibility holds. The geometric recurrence 3e'=4e rather than the two-sided recurrence of that compiler is essential. The older [equal-clock and primorial-return archive](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session327_clock_orbits_and_activation_20261114/EQUAL_CLOCK_ORBITS.md) distinguishes literal phase from a height bound. Here both the modular control and the height expense are recorded.
