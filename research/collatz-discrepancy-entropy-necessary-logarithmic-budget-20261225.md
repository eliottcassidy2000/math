# Collatz affine discrepancy and entropy: a necessary logarithmic height budget

25 December 2026. Strengthens [Hadamard's bounded-collar infinite-seed obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1798234993637149) from a specific rotation schedule to arbitrary parity languages. It separates the unbounded families of finite fresh joins (which are valid) from a single realizing positive integer orbit.

Let x_t be the ordinary positive shortcut Collatz orbit, a_t∈{0,1} its parity, A_t=Σ_(j<t) a_j, and put
    D_t=A_t log_2 3−t.
This is the abelianized log-slope register; iterating the actual affine maps gives exactly
    x_t=2^D_t (x_0 + (1/2) Σ_(j<t) a_j 2^(−D_(j+1))).
Indeed a step is x_(j+1)=2^(D_(j+1)−D_j) x_j + a_j/2. The formula retains the affine translation debt, which a pure homogeneous clock loses.

## Entropy lower bound from the actual discrepancy

Suppose a hypothetical infinite positive orbit satisfies, for fixed a,b≥0 and constant C,
    −a log_2(t+1)−C ≤ D_t ≤ b log_2(t+1)+C.
Then x_t=O((t+1)^(1+a+b)) by the displayed exact formula. Its parity cannot be eventually periodic, since A_t/t→1/log_2 3 (irrational), so all physical states are distinct. If p(L) is the number of distinct length-L factors of the parity word, the first Ω(2^(L/(1+a+b))) physical entrances lie below 2^L. They cannot share a length-L parity factor because the parity-vector bijection gives a unique entrance residue mod 2^L. Hence
    liminf_(L→∞) log_2 p(L)/L ≥ 1/(1+a+b).        (1)

Consequently if its parity language is known to have upper factor entropy h (bits per step), then
    a+b ≥ 1/h−1,
with h=0 ruling out all such logarithmic discrepancy bounds.

This is a necessary budget for an actual positive integer orbit, not for an arbitrary infinite 2-adic parity address.

## Universal sublogarithmic obstruction to any proper binary language

If D_t=o(log t), for every epsilon>0 apply (1) with a=b=epsilon (and absorb finitely many times in the constant). The parity language must have full binary entropy one. Any missing finite word w of length r yields p(L)≤2^r(2^r−1)^floor(L/r) by partitioning each factor into length-r blocks. Its entropy is then ≤log_2(2^r−1)/r<1. Thus **every finite binary word must occur** in any positive integer orbit with sublogarithmic homogeneous discrepancy. In particular such an orbit cannot avoid long even strings, long odd strings, or any prescribed local pattern.

As a corollary no positive integer orbit whatsoever can have D_t uniformly bounded above and below: a run of zeros longer than the strip width would leave the strip, so it forbids a fixed word. This is a direct ordinary-integer impossibility for *all* bounded log-slope schedules, not just the greedy E/C rotation. It does not show that a divergent orbit cannot have critical limiting odd frequency with larger fluctuations.

More quantitatively, avoiding a fixed word of length r forces
    a+b ≥ r/log_2(2^r−1)−1 >0
for any logarithmic envelope on D_t.

## Finite macro alphabets: a much larger quantitative price

For a dictionary of distinct finite parity words of lengths l_1,…,l_M, M≥2, each at least one, let h_* be the unique positive solution of
    Σ_i 2^(−h_* l_i)=1.
The factor entropy of concatenations of its words is at most h_*: a factor begins in one of finitely many positions inside a dictionary word, then traverses whole dictionary words, then terminates at one of finitely many offsets. The number F_n of whole-word sequences of total length n obeys the standard recurrence F_n=Σ_i F_(n−l_i), F_0=1,F_negative=0. Induction gives F_n≤2^(h_* n), and bounded endpoint overhead does not change the entropy. Ambiguities in parsing can only reduce the number of distinct parity factors.

Thus every actual positive integer realizing an infinite sequence of these macro words and any logarithmic D_t envelope must satisfy a+b≥1/h_*−1. This strengthens exclusion of the chosen greedy schedule: one may choose the macros using arbitrary feedback, arbitrary switching order or noncomputable choices, and the price is still necessary. For the actual displacement-four E11/C13 dictionary, h_* solves 2^(−11h)+2^(−13h)=1 (h_*≈0.083534755), so the necessary combined logarithmic envelope coefficient is about 10.97 in base two. Even the simpler bound h≤1/11 gives a+b≥10. For the slower E19/C27 dictionary the crude lower price is 18. For ghost E22/C19 it is likewise at least 18.

This is not contradicted by the [arbitrarily long equal-duration first joins with single cooling halving](https://github.com/eliottcassidy2000/math/commit/00ab08fbcb74354fbfb390206b7bdee5fb63eaf2) or [ghost-rail construction](https://github.com/eliottcassidy2000/math/commit/d8d3ec63515846468e8c809146e8b4bb7876a853): a new arithmetic progression of seeds is used at each finite depth. It complements the [moving-target Roth run bound](https://github.com/eliottcassidy2000/math/commit/75c50d19c7d3aa271ed54f5c17d485650e2dbb9e), which constrains renewal frequency using the same physical height but does not independently restrict the factor entropy of the macro language. The general Collatz conjecture remains open.
