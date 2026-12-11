# Erdős #49: two prime-pair tests can nearly remove the dyadic cap

The [three-test construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796988226038159?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) and [exact comparison tradeoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796988281011209?thread_ts=1796855245.499679&cid=C0CR5PHT4LR) price complete removal of the dyadic cap. There is a quantitative intermediate result: under just the two fixed Hardy–Littlewood lower estimates for `q, 2q−1` and `q, 4q−3`, the cap may be as large as

```
d ≤ c log n,    for any c < 1/(log 4 − 2 C₂),
C₂ = product_{p>2} (1 − 1/(p−1)^2).
```

This is a cutoff multiplier of about 15.16, versus the unconditional starting multiplier about 0.72. With one of those two tests, the analogous multiplier is 1/(log 4−C₂). The statement is still restricted to the small-cofactor family and conditional on the short-window pair lower bounds; it establishes neither those estimates nor unrestricted exact #49.

Here is the general bookkeeping. As in [Riemann's Hall proof](riemann_erdos49_small_cofactor_local_hall_capacity_20261211.md), use a window of length h=X/(10D²) ending at X, and order the totient-ratio blocks. The dyadic block is a single interval J. Its smooth density relative to primes is at most

```
1 + (log 4 − 1/c)/log X + O(1/log² X),
```

by the geometric tail after floor(log₂(c log X)) and the first two moments of the retained dyadic weights. A fixed bank of tests at selected dilations has conflict coefficient β on J, meaning at least (β+o(1)) |J|/log² X isolated conflicting pairs before discarding one endpoint. The lower pair hypotheses need only hold uniformly on the affine pullbacks of J with |J|≥h/log X, for the finitely many chosen dilation levels. Endpoint shifts cost O(1), and two different edge instances sharing a physical endpoint contribute O(|J|/log³ X) in total by the [dimension-three fixed-form upper sieve](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/), as in the three-test proof. Thus if β>log 4−1/c, there is a fixed margin of order |J|/log² X. If J is shorter than h/log X, ignore its conflicts; its overshoot is O(h/log³ X) plus the same global prime error. The complement then has length h(1−o(1)) and a non-dyadic fixed density gap. Combining these cases gives a uniform positive margin of order h/log² X; the prior prime and perfect-power reservations fit just as before.

Each of the two forms has base coefficient C₂/2 at lower cofactor 2. Use it also at lower cofactors 4 through 2^B; its contribution is C₂(1−2^(−B)). All these endpoints belong to the old cap for sufficiently large X. A fixed large B realizes arbitrarily close to C₂ per tested form and proves the stated strict ranges. This also gives the optimal limiting coefficient per one or two hypotheses inside the same fixed dilation-and-edge-count method, by the base-weight upper bounds in the tradeoff result. It does not rule out stronger estimates by taking a different class of conflicts.
