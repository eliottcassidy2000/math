# Linked Frobenius probes: uniform radix and error-correcting batches

On a calibrated two-source Artin bank, [a split-only probe is an equality test](https://github.com/eliottcassidy2000/math/commit/ec4b3c80bb6c18b7cc9db70beebcdc65ce2584aa). [The quadratic refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1796926449283589) asks for the quadratic class of the symbol's exponent relative to a fixed nonzero reference symbol. The same construction with the d-th power coset, d|p−1, d≥2, gives a generator-free d-color reading of t−λ, with a separate zero.

For m candidates the adaptive query cost is at most **ceil(log_d m)+9**, with the additive constant independent even of the radix d. The decision-tree bound below is within an absolute constant of this. There is also a deterministic nonadaptive batch that corrects e adversarial read errors whenever an explicit binomial inequality holds.

## A radix-uniform adaptive bound

Write χ for a multiplicative character of order d, extended by zero at 0. It can label the coset readings without choosing a generator in the cyclic field: take the exponent relative to the fixed nonzero reference, and then its class in F_p^×/(F_p^×)^d. For a current candidate set S of size m, at a query t let m_t=m−1_(t∈S) and let n_j(t) be the d nonzero bucket sizes. For every 1≤k<d, the exact translated-character correlations are p−1 on the diagonal and −1 off it. For the latter, (t−λ)/(t−μ) bijects F_p minus λ,μ with F_p^× minus 1, and the character sum there is −1. Parseval on the d colors therefore gives
```
average_t Σ_j (n_j(t)−m_t/d)^2
 = ((d−1)/d)(m−m²/p) ≤ m.
```
Some query leaves at most m/d+sqrt(m) candidates in every nonzero branch. Thus the square root of the surviving size obeys
```
sqrt(m_next) ≤ sqrt(m)/sqrt(d)+sqrt(d)/2 .
```
After ceil(log_d m_initial) such steps it is at most 1+sqrt(d)/(2(1−1/sqrt(d))), so the surviving m is at most 6d for all d≥2. This is not yet a radix-independent remainder.

For any fixed pair of distinct candidates, the exact collision probability of one uniform t is
```
q=((p−1)/d−1)/p < 1/d.
```
In fact equality of the nonzero colors means the same ratio as above belongs to the subgroup of d-th powers, excluding 1. Zero never collides for a distinct pair. Averaging the number of colliding unordered pairs, some query has every bucket of size at most 1+m/sqrt(d). Starting at 6d, apply this twice to leave at most 8 candidates, then use at most 7 zero/equality queries. This proves the uniform additive bound. In the opposite direction a depth-k tree has at most 1+d times the previous leaf count in the recursive sense L_k≤1+d L_(k−1), because a zero outcome identifies at most one candidate and the d colors are the only other branches. From L_0=1, it follows that m≤(d^(k+1)−1)/(d−1).

## Linked probes with corruptions

Choose n query locations independently and uniformly, allowing repeated reads. The Hamming distance between the codewords of two fixed candidates has distribution Bin(n,1−q). If
```
binom(m,2) Σ_(j=0)^(2e) binom(n,j) (1−q)^j q^(n−j) < 1,
```
there exists a batch with distance at least 2e+1, so nearest-codeword decoding corrects any e corruptions. It can also be chosen deterministically: starting from the displayed expected bad-pair count, fix query locations one at a time without increasing the conditional expectation, using the exact binomial tail for the remaining coordinates of each pair. After the last query the count is an integer below one. With e=0 it suffices to take ceil(2 log_d m) locations, extending the quadratic nonadaptive construction to all radices; e>0 quantifies the added redundancy. This is a design for linked Artin readings, not a noisy model of the single-prime density table and not a new prime existence assumption.

## Finite exact check of the one-query collision count

```python
for p in (7,13,19,31):
    for d in range(2,p):
        if (p-1)%d: continue
        color=lambda v: pow(v%p,(p-1)//d,p)
        for a in range(p):
            for b in range(a):
                hits=sum(color(t-a)==color(t-b) for t in range(p))
                assert hits==(p-1)//d-1
```
