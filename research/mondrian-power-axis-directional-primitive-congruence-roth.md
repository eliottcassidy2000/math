# Fixed congruences and a chosen side do not cost a Roth exponent

In the [power-axis Mondrian frontier](https://github.com/eliottcassidy2000/math/blob/bfcd1899f5823c97690519db4dc8a6b63cc6f099/research/mondrian-power-axis-higher-degree-aspect-law-and-square-direction-density.md), now prescribe **one exact primitive residue class of both roots** modulo M, and prescribe whether the board is wider or taller. For every fixed k≥2 and every fixed M, the best strict aspect excess remains B^(−1/k+o(1)); the physical gap of every optimizer remains B^(1/2−1/k+o(1)). This includes any finite set of exact prime valuations of the roots that does not force a common divisor. It explains how a mark can eliminate both minimal Pell orbits in one direction without worsening that direction's eventual exponent. It does not give a new effective version of Roth.

## Directional approximation lemma

Let θ>0 be irrational algebraic, and prescribe (p,q)≡(r,s) mod M with gcd(r,s,M)=1. Let p_j/q_j and p_(j+1)/q_(j+1) be two successive convergents, the first chosen on the requested side. The matrix with these columns has determinant ±1. Hence there are unique coefficient residues a0,b0 mod M for which

    (p,q) = a(p_j,q_j) + b(p_(j+1),q_(j+1))

has the requested residue. Their pair is primitive modulo M. Choose 1≤b≤M in its residue. For each prime dividing b but not M impose a≡1 modulo that prime. At any prime dividing both b and M, a0 is already a unit. The Chinese remainder theorem therefore gives a>b with gcd(a,b)=1 and a≤M²+M. Unimodularity makes gcd(p,q)=1. This is a positive combination, and stays strictly on the first convergent's side since a>b and the second signed convergent error has smaller magnitude:

    |q_(j+1)θ−p_(j+1)| < |q_jθ−p_j|.

The denominator is ≤(M²+2M)q_(j+1), whereas its error in slope is at most 2/(q_j q_(j+1)), since q≥a q_j and the first convergent error numerator is <1/q_(j+1).

For denominator cap X choose the last pair in the requested parity with (M²+2M) q_(j+1)≤X. The next admissible pair starts two indices further. The successive-denominator consequence of [Roth](https://doi.org/10.1112/S0025579300000644) gives q_j=(X/(M²+2M))^(1−o(1)) whenever X/(M²+2M) tends to infinity. More precisely, the loss in the exponent can be bounded uniformly over M and the residue by the same Roth denominator bound at Y=X/(M²+2M). Thus the directional signed error under the cap is at most Y^(−2+o(1)). For fixed M, Roth on all primitive pairs gives the matching lower exponent. This also works for M=X^o(1), uniformly over primitive residue pairs, preserving the exponent. For M≤X^γ, γ<1/2, the upper bound is X^(−2+4γ+o(1)), not claimed sharp.

## Mondrian application

Apply the lemma to θ=(672/275)^(1/k), p=y,q=x. This θ is irrational by the valuation at 3. For approximants sufficiently close, all constructed ratios avoid the finitely many forbidden tile stretches, since the square-canvas stretch is legal. The budget is x^k y^k≈constant·q^(2k), and the physical gap is the relative gap times the shorter side. The same optimizer-denominator argument in the unmarked case applies: the sharp exponent in relative error and Roth force every optimizing q to be B^(1/(2k)+o(1)). The claimed exponents follow for both signs separately, even when the two minimum absolute gaps behave very differently.

Archive moves used here: [frieze modular valuation marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-orientation-square-class-and-ferrers-color-layers.md) preserve a named coordinate, [Collatz square joins](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/collatz-square-join-pell-mod19-three-realized-cells.md) distinguish a congruence from an actual integral lift, and [Pell fourth-power entry](https://github.com/eliottcassidy2000/abstract-structures/blob/76164b97bc1d63f66a8fd2d0105df5e4d98a133e/abstract-concepts/fourth-power-pell-seed-and-exact-mark-tower.md) is an example where a finite gap really disappears under a mark. The determinant-±1 adjacent basis is the exact transport in this proof, not a heuristic averaging assumption.
