# A logarithmic improvement to the Collatz thin-orbit bound

Use shortcut T, put α=log₃2, H=H₂(α)=0.949955527188…, ρ=α/(1−α), and κ=log₃ρ. Uniformly over finite positive orbit segments with no repeated vertex, the number N(X) of visited integers at most X satisfies, as X→∞,
```
N(X) = O( X^H (log X)^(κ/H−3/2) log log X ).
```
The implied constant is absolute, including independence of the seed and length. Thus the exponent on log X is approximately −0.98621. This refines the [September thin-orbit bootstrap](https://github.com/eliottcassidy2000/math/commit/a849352e9de7330db0e0a7a224ff40b137e1c9f4), which gave O_ε(X^(H+ε)). The new ingredient is to keep *every* prefix of a nondipping window rather than keeping only its endpoint. This complements the [strip entropy calculation](https://github.com/eliottcassidy2000/math/commit/879180792ab66870f141cb40ff537ea045121731) and the [ambient topology atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/fb96d73834f6beb700276684fd7d8cbd813ec9e8): regularity of a target is not itself a uniform bound on its marked orbits.

## 1. Weighted ballot count

For a length-k parity word, let D_j=S_j−αj. For b≥0 the number of words satisfying D_j≥−b for every j≤k is
```
O(2^(kH) ρ^b (b+1) k^(-3/2)).
```
(The bound is intended for b=O(log k). It is also valid for b≥0 after enlarging the constant.) Tilt to independent Bernoulli(α) bits. The tilted walk D is centered with bounded increments and nonzero variance; a word has tilted mass 2^(-kH)ρ^(D_k).

Elementary survival estimate for either sign of this centered increment: starting at z≥0, the probability of staying nonnegative m steps is O(min(1,(z+1)/√m)). For z<√m, stop on exit from [0,√m). This exit has finite expected time from the uniform positive probability of exiting in a block of all upward steps. Overshoots are bounded by 1, so the martingale for position bounds the chance of upper exit by (z+1)/√m. The martingale for squared position minus variance times time bounds mean exit time by O((z+1)√m). Markov's inequality and the upper-exit probability prove the claim. For z≥√m the trivial bound suffices.

Split k into three consecutive blocks of comparable size. On D_k in [−b+j,−b+j+1), j≥0 integer, the first block must survive with initial credit b. The reversed last block with increments sign-reversed must survive with initial credit j+1: its partial sums are D_(k−i)−D_k. Conditional on both outside blocks, the middle block must end in an interval of length one, whose tilted probability is O(k^(-1/2)) by the largest binomial atom (Stirling). The three resulting factors give O((b+1)(j+2)k^(-3/2)). Undo the tilt by multiplying by at most 2^(kH)ρ^(b−j) and sum over j. This proves the word count.

## 2. Bootstrap at a logarithmic drop factor

Write k=floor(log₂ X), L=d(log X)^(1/H) with an absolute constant d to be chosen large. Ignore the final k points of the segment. Charge a point y≤X if it has any of its first k successors below y/L. Each landing point is ≤X/L and gets at most k charges, since a landing index and elapsed time identify the source index. Thus there are at most kN(X/L) such sources.

Among the other points, discard y<2L(3/2)^k by bounding their count by that threshold. This is o(X^H (log X)^C) for any fixed C because log₂(3/2)<H. For the rest the affine identity at each j≤k is T^j(y)=(3^S_j/2^j)y+e_j, with 0≤e_j≤(3/2)^j−1 by the recurrence e_(j+1)≤(3/2)e_j+1/2. Hence T^j(y)≥y/L forces D_j≥−log₃(2L). All k-bit cylinders are single residues modulo 2^k, with at most two positive representatives at most X. Apply part 1 at b=log₃(2L). With B=κ/H−3/2 and F(X)=X^H(log X)^B log log X, the ignored terms and all noncharged points total O(F(X)). We get
```
N(X) ≤ kN(X/L) + O(F(X)).
```
For sufficiently large X the ratio kF(X/L)/F(X) tends to d^(-H)/log 2. Fix d making the limit less than 1/2. Strong induction on integer X (N(X/L)=N(floor(X/L)); F is eventually increasing) absorbs the recurrence with one absolute initial constant. It applies to each segment without changing constants.

## 3. Necessary drift for a positive boundary survivor

If an actual positive orbit has D_j≥0 at all times, write M_t=max_{j≤t}D_j. The affine expansion gives n_j≤3^M_t(n+t/3) for every j≤t, and n_j≥n+S_j/3^(M_j+1) even without any boundedness assumption. To rule out repeated vertices in this setting, an eventual positive cycle would have block multiplier a=3^s/2^ℓ strictly below one from its positive affine offset and fixed point; repetitions would eventually give D_j<0. Therefore the first t+1 vertices are distinct.

Let X=3^M_t(n+t/3). If M_t>log₃ t the lower bound below already holds. Otherwise log X is comparable to log t. Applying section 2 to these t+1 vertices and taking logarithms yields, for each fixed seed n and all sufficiently large t,
```
M_t ≥ (1/H−1) log₃ t + (3/2−κ/H)/H · log₃ log t
      − (1/H) log₃ log log t − O_n(1).
```
Thus the record parity drift of an actual boundary survivor must beat both a leading logarithmic fence (coefficient 0.0526808586…) and a positive log-log correction. This does not exclude unbounded drift or prove Collatz.
