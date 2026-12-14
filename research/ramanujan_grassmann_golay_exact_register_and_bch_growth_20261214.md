# Golay codes give exact Grassmann circuit registers

Use the [coefficient-register criterion](https://github.com/eliottcassidy2000/math/blob/8d3f26d9a024898e19f59f66f857496bff7c96fc/research/ramanujan_grassmann_circuit_optimal_linear_register_arc_gate_20261214.md) for exact joint fixed-count ranks on complementary Grassmannians. A matrix with m marked columns supplies a valid register of degree e>k precisely when its check kernel has minimum distance at least k+1. The special full-support prohibition only matters when e=k. This is more than a shared numerical occurrence: a parity-check matrix is directly the coefficient table of the mixed rank probe.

## Exact Golay ranges

| Field | Plane dimension k | Number m of returns | Least coefficient degree |
|:--|--:|:--|--:|
| F₂ | 6 | 19–23 | 11 |
| F₂ | 7 | 20–24 | 12 |
| F₃ | 4 | 7–11 | 5 |
| F₃ | 5 | 8–12 | 6 |

At the unextended endpoints, the binary [23,12,7] and ternary [11,6,5] Golay parity checks meet the Hamming sphere bound exactly: 2^11 syndromes account for all binary errors of weight ≤3, and 3^5 for all ternary errors of weight ≤2. The original [Golay paper](https://doi.org/10.1109/JRPROC.1949.233620) introduced the codes; the archive's [Paley history replay](https://github.com/eliottcassidy2000/math/blob/a551081f3b038f2c87cb9398e1068cad5a338584/05-knowledge/results/paley_history_polynomials_20261130/HISTORIES-decode.py) explicitly constructs both. In particular the 2,047 nonzero binary syndromes in the [23-cell centroid archive](https://github.com/eliottcassidy2000/math/blob/a551081f3b038f2c87cb9398e1068cad5a338584/05-knowledge/results/ramanujan_binary_golay_89_cell_associativity_six_mark_torsion_20261212.md) are the same syndrome space used to prove the 11-slice lower bound. The old centroid grouping and the Grassmann probe are different operations on it.

For the binary k=6 range, the radius-three sphere at m=19 already has size 1160>2^10; shortening Golay preserves distance at redundancy at most 11. For ternary k=4 the radius-two volume is 2m²+1, already 99>3^4 at m=7. For the extended cases add a total-sum coordinate: the extended codes have parameters [24,12,8] and [12,6,6]. Binary distance eight follows from parity and the original minimum seven. In the ternary archived construction, direct enumeration of 729 words gives distance five before extending and six after adding minus the coordinate sum; in particular every weight-five word has nonzero sum. Shortening proves the upper bounds. Conversely puncturing any proposed check kernel of distance at least eight or six lowers its redundancy by exactly one and lowers its guaranteed distance by at most one (puncturing is injective at distance >1). Apply the just-proved lower bounds to lengths m−1. Every table entry exceeds k, so there is no hidden e=k boundary case.

## Binary growth for every fixed plane dimension

Let h=floor(k/2)≥1 and r=ceil(log₂(m+1)). Subset sums of up to h distinct columns must be different; otherwise a union of at most 2h columns would be dependent. Therefore
```
log₂ [Σ_(j=0)^h binom(m,j)] ≤ e
≤ max(k+1, h·ceil(log₂(m+1)) + (k mod 2)).
```
For the upper bound choose m distinct nonzero x∈F_(2^r) and columns (x,x³,…,x^(2h−1)) over F₂; if k is odd append a parity row. This uses the [Bose–Ray-Chaudhuri mechanism](https://www.sciencedirect.com/science/article/pii/S0019995860902874). A binary relation on t≤2h distinct x forces the sums of all odd powers through 2h−1 to vanish, hence also every even power through 2h by squaring the appropriate lower exponent. The first t power rows then form a Vandermonde matrix after factoring a nonzero x out of each column, excluding the relation. The added row excludes an odd relation when k=2h+1. If the resulting actual rank is at most k, add independent rows to dimension k+1 to avoid the full-support exception (m>k). Thus e=floor(k/2)·log₂m+O_k(1) for fixed k.

This transfers the archived Paley/Golay registers into a concrete optimal marked read and puts the broader binary problem on classical coding redundancy. It neither asserts an analogous sharp nonbinary asymptotic nor constructs an absolute shtuka.
