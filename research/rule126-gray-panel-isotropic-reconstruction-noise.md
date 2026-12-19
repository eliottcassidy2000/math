# Typical isotropic read noise in the Rule 126 Gray panel

The [condition-number certificate](https://github.com/eliottcassidy2000/abstract-structures/blob/184664acf4cea01cffe1f0c519929fba3e0e28f5/abstract-concepts/rule126-gray-panel-norm-growth-transfer.md) prices the worst direction. The [reciprocal spectrum and second trace moment](https://github.com/eliottcassidy2000/abstract-structures/blob/b027e10588208a546e6f6d83e659f25e8a2150a7/abstract-concepts/rule126-gray-panel-reciprocal-spectrum.md) give a different, exact answer for typical independent read noise.

Let M_k be either Gray incidence panel on N=2^k rows. If each observed row value is disturbed by an independent real standard Gaussian Z_i, the squared reconstruction error is Y_k=||M_k^(-1)Z||². Then

    E Y_k = 3^k,
    Var Y_k = 2 B_k,
    B_0=1, B_1=7, B_(k+2)=7 B_(k+1)-2 B_k.

Indeed orthogonal diagonalization expresses Y_k as a weighted sum of independent squares with weights the eigenvalues of M_k^(-T) M_k^(-1). By reciprocity their multiset equals the Gram spectrum of M_k. Its trace counts the ones in the panel: a row of offset weight w has 2^(k-w) allowed Gray words, so the trace is 3^k. Its second trace moment is B_k. The Gaussian square has mean one and variance two, proving both formulas. This probability refers to perturbing the measured rows and inverting the exact matrix, not randomizing its entries.

Consequently 3^(-k)Y_k converges to one in mean square, and almost surely on any common probability space carrying the rows for all k. For the last assertion use Chebyshev and Borel-Cantelli: the relative variance is exactly 2 B_k/9^k and is asymptotic to a positive constant times ((7+sqrt(41))/18)^k. The reconstructed rms noise per coordinate, divided by (3/2)^(k/2), therefore tends to one. Similarly ||Z||²/2^k tends to one, so the same amplification scale holds for a uniformly random unit direction Z/||Z||. It is strictly smaller than the worst inverse-norm growth from the cited certificate, despite growing exponentially.

The structural distinction is three-way: the Smith invariants see exact divisibility; the reciprocal singular spectrum forces half the singular directions to be no greater than one, counting any unit directions on both sides; nevertheless a random isotropic perturbation has exponentially growing rms amplification. A typical random direction is not a typical singular direction. This is an exactly quantified version of the difference between pooling rows and retaining a particular fixed column. It is a Rule 126 readout control, not a Rule 30 result or a model for actual prime-gap noise.
