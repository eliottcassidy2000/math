# Four slots are optimal for the first-moment uniform CRT law

For all sufficiently large primes and every power p^a, any prescribed index sum and cubic total admit a probability law on **four** indices with every physical index exactly uniform. The cubic is any fixed rational cubic, at primes of good degree. This improves the two independently obtained five-slot bounds ([Walsh pair count](https://github.com/eliottcassidy2000/math/commit/92a1c8ff7a5a76b8b5808ae2072ba98bf4dac71b), [Euler’s hub repair](https://github.com/eliottcassidy2000/math/commit/e534d3e271e80e9cecd05ce7a20e43933f183e6e)). It is **sharp**: with only three indices, pin x to the prescribed sum S; the remaining pair must be opposite, so its cube sum is zero. If the target cubic sum is not S³, that input can never occur. Translating and subtracting linear and constant terms reduces the claim for a general cubic to the two targets S,J for sum of inputs and sum of cubes.

The same product law now gives four distinct indices from a periodic bank of density >3/4 modulo arbitrary products of powers of the allowed primes. It does not bound their positive heights.

## 1. Pay the opposite pair before correcting the regular law

Work over F_p and prescribe (S,J). The potentially singular two-pin rows are the **distinguished inputs**
```text
C = {c : c³+(S−c)³=J}.
```
For S≠0 there are either zero, one, or two such c, with the mate d=S−c. A tuple containing c necessarily has the form (c,d,t,−t) up to order: with one input fixed, the identity (a+b)(b+c)(c+a)=((a+b+c)³−a³−b³−c³)/3 for the other three forces an opposite pair.

If C is nonempty, give mass 2|C|/p to a donor law: take a distinguished pair (c,d), take t uniformly away from the at most four values ±c,±d, and randomly permute (c,d,t,−t). Its contribution to the marginal of each element in C is exactly 1/p, whether c=d or not, and on any other physical index it is O(p^−2). Every donor tuple has two different slopes remaining after any one coordinate is pinned, because t² differs from c² and d² and, when c≠d, also c²≠d² (as S≠0). For C empty use no donor. If S=0,J≠0 then C is empty and the regular analysis below applies.

If S=J=0, use (t,−t,u,−u) with t,u individually uniform and t²≠u². Such a uniform pairing exists by Hall: each side of F_p has at most two forbidden neighbors per vertex, so for p≥5 the graph has minimum degree at least p/2 and a perfect matching. The tuple then obeys the same pinned Jacobian test. This handles the fully singular target without averaging it into the regular law.

## 2. The regular marginal and a small quadratic-character operator

Restrict all inputs in the remaining law to R=F_p\C, or all of F_p when C is empty. Normalize the constraint weight by p² relative to four independent uniform indices. Delete every tuple on which a slope value 3x_i² occurs at least three times. This is exactly the bad pattern for the two-row Jacobian to have full rank after some one coordinate is pinned.

For any pinned x∈R, the removal costs O(1/p) in its normalized marginal. A tuple with a distinguished other index c∈C leaves a pair of prescribed nonzero sum S−x−c (else x would be its excluded mate), hence at most two choices. For the slope deletion, if x lies in the triple with common square, two further indices are ±x and the last is fixed by the sum. If x does not lie in that triple, the other three are signed copies of one t, with signed multiplicity ±1 or ±3; the sum fixes t, leaving O(1) choices. The same reasoning handles all four slopes equal.

Let c(x) be the remaining unnormalized marginal ratio. Before deletions the other three have prescribed sum s=S−x and cubic total t=J−x³. In pair-sum coordinates their count is on
```text
a+b+c=2s,     abc=(s³−t)/3 ≠0.
```
The resulting plane cubic is geometrically irreducible: its highest homogeneous factors are a,b,a+b, so any line component would require a, b or a+b to be constant, and none can make the displayed nonzero product constant along a line. The usual [Hasse–Weil curve estimate](https://doi.org/10.2307/2372655), with the bounded points at infinity and singular preimages removed, yields c(x)=1+O(p^−1/2) uniformly.

Given x,y∈R, let l=S−x−y and W=J−x³−y³. If l=0 then W≠0, so the pair kernel equals zero. Otherwise the unfiltered normalized kernel is
```text
K_0(x,y)=1+chi(F_x(y)),     F_x(Y)=3(S−x−Y)[4(J−x³−Y³)−(S−x−Y)³].
```
Indeed writing the remaining two indices as (l±z)/2 gives 3l z²=4W−l³. At l=0 correct the formula by subtracting 1; this is at most one entry per row. Let M be the kernel chi(F_x(y)) on R, in L² with measure 1/p per index. Then **||M||₂→₂=O(p^−1/4)**. To see this, for each x the distinguished root y_0=S−x of F_x is simple (the other factor is nonzero). Apart from x′=x and at most three other x′, F_(x′)(y_0)≠0: after the linear factor the equation in x′ has degree three with nonzero leading coefficient. Thus F_xF_(x′) is not a square for all but O(1) entries per row of the normalized Gram kernel MM*. The [Weil quadratic-character bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) bounds the good correlations by O(p^−1/2). Omitting the at most two excluded inputs from the y sum costs O(1/p). The bad correlations are bounded by 1 and only O(1) occur per row. The Schur bound gives the asserted norm. Here the full operator, not just the average of two outputs, is controlled.

Denote by K the filtered kernel. The rank-defect removals have symmetric nonnegative loss with row sums O(1/p), and the l=0 correction has the same size. Hence K is O(p^−1/4) from the positive constant averaging operator P_R in L². The individual values of K are bounded by 2.

## 3. Fill the remaining marginals exactly

Let b(x) be one minus the donor contribution relative to uniform at x∈R; it is 1+O(1/p). Reweight each good regular tuple by 1+sum h(x_i). Its remaining marginal ratio is c+(cI+3K)h; solve this equal to b. The operator is an o(1) perturbation in L² of I+3P_R, whose inverse has norm at most one. Hence ||h||₂=O(p^−1/2). Pointwise the equation gives
```text
h(x)=(b(x)−c(x)−3Kh(x))/c(x),
```
so boundedness of K and c close to one give ||h||∞=O(p^−1/2). The regular density factor is positive for sufficiently large p. Add the donor law: all marginals are now exactly uniform, including the distinguished coordinates. Every tuple has the two-row Jacobian test after any pin, so the [one-pinned Hensel and CRT lift](https://github.com/eliottcassidy2000/math/blob/127f6ba560bc8964f4cb7c0b4c7743ae0bf1b998/research/pollock-uniform-marginal-four-six-eight-slot-crt-couplings.md) applies unchanged.

The special pair behaves like a marked transaction that has to be paid in the same frame before using the spectral inverse on the residual. This is not the same as dropping a singular column, which would fail to leave any completions for its pinned vertices. Together with [three slots for one mark](https://github.com/eliottcassidy2000/math/blob/d317142c6a492f6df33978f151eec2b5e9c52683/research/pollock-three-slot-uniform-crt-isolate-the-exceptional-cubic-fiber.md) and the [sharp six-slot three-moment law](https://github.com/eliottcassidy2000/math/commit/6687daa04347575d234a64ad3ed7f1b7de5d8213), the exact large-prime-power marginal slot budgets are 3,4,6. Two slots cannot give all scalar uniform marginals for a nonuniform output histogram: it would need to equal its reflection for every target, hence be invariant under all translations. The five cubic families have nonuniform output histograms at arbitrarily large primes (use p≡1 mod3 for pure cubing, and the [ordinary cubic collision count](https://github.com/eliottcassidy2000/math/commit/6b10eb527571bf9bc60f78306b58aefafeb9258b) for all the other cubics).
