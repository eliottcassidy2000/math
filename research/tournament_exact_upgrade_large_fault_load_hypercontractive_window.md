# Large-load tournament exact upgrades cost more than four per protected reply

Once the full mod-four report is trusted, a fixed exact bank must supply at least b distinguishing replies for each cut/converse pair. Let M(b) be the least bank size when the order may be chosen freely (large enough); the lower bound below holds at every order, even with repeated addresses, and the upper uses distinct addresses. Then
```
4b + Ω(sqrt(b)) ≤ M(b) ≤ 4b + O(b^(2/3)).
```
In particular M(b)/b tends to four, not five. The earlier [all-order small-load anticode bound](https://github.com/eliottcassidy2000/math/blob/6d413c2d5c98ea3ac5a237ae35a329f4b0dca0e0/research/tournament_mod4_exact_upgrade_one_erasure_all_orders_fourier.md) gives the **exact** first few prices (five, ten, fifteen) but a logarithmic-scale general obstruction. This one uses that each seam has Fourier degree four in the vertex labels.

## Uniform lower bound from degree four

For m chosen seams let f be the coverage count. For independent uniform vertex signs, f has mean m/4. Write Z=f−m/4 and σ²=E[Z²]. Each seam contributes its two weight-two duad characters and its weight-four union character with coefficient 1/4. The coefficients have the same sign, so Parseval gives σ²≥3m/16 even when characters repeat. The [Bonami inequality](https://www.cs.cmu.edu/~odonnell/papers/Analysis-of-Boolean-Functions-by-Ryan-ODonnell.pdf#page=247) gives ||Z||₄≤9σ for this degree-four polynomial. Interpolation between L¹ and L⁴ yields
```
E|Z| ≥ ||Z||₂³/||Z||₄² ≥ σ/81.
```
The positive and negative masses of a mean-zero real variable agree, so some cut has Z≤−σ/162. Thus f≥b everywhere forces
```
m−4b ≥ 4σ/162 ≥ sqrt(3m)/162 ≥ sqrt(12b)/162.
```
The essential ingredient is a one-sided fluctuation: a lower bound on the *variance alone* could miss it if there were rare very large positive deviations.

## Sampling distinct seams gives the upper bound

Take n=ceil(b^(1/3))+6 and choose m=ceil(4b+32 b^(2/3)) distinct seams uniformly without replacement from the 3 binom(n,4) possible locations. The latter is larger than m for sufficiently large b. For any fixed coloring, a uniformly chosen duad is monochromatic with probability at least 1/2−1/(2(n−1)), attained at as balanced a coloring as possible (rounded upward for odd n). Conditional on the first duad being monochromatic, apply the same bound to the remaining n−2 vertices. Thus one uniform seam covers with probability ≥1/4−1/(2(n−3)), uniformly over cuts.

For sufficiently large b (e.g. b≥32^3), m≤5b+1 and n−3≥b^(1/3), so the mean coverage is at least b+5b^(2/3). [Hoeffding's sampling-without-replacement bound](https://doi.org/10.1080/01621459.1963.10500830) makes each fixed cut's failure probability at most exp(−2·25 b^(4/3)/m). The union bound over at most 2^n cuts is <1 for all sufficiently large b. Hence such a bank exists on O(b^(1/3)) labels, and embeds unchanged in any larger board. The argument is an existence bound, not a sharp finite construction; no mod-four replies are counted or corrupted.

The [four-character exact seam audit](https://github.com/eliottcassidy2000/math/blob/662e7733223ab1826bb4468fe26d71473f6a6e08/research/tournament_mod4_seams_exact_binary_fibers_and_one_integer_read_20261215.md) supplies the polynomial, the [anticode Singer archive](https://github.com/eliottcassidy2000/math/blob/59534f504b8444c49df8feb3d8ad69405f6bc9e1/research/ramanujan_project11_singer_bank_antigriesmer_punctures_20261215.md) distinguishes worst-case coverage from total cardinality, and the [tournament vote archive](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcb884f38d9a74421beccfcf058/07-reflections/fkn-arrow-and-the-tournament-as-a-vote.md) suggested applying low-degree Boolean structure to a tournament read. Closing the square-root versus two-thirds-power gap remains open here.
