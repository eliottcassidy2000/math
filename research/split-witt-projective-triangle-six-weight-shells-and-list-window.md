# Six low-weight shells and a two-candidate window for projective triangle phases

Continue [the minimum projective triangle distance](https://github.com/eliottcassidy2000/absolute-shtuka/blob/83ef8db72d3550bd69ab3c9fc867617f2ddf137a/sources/split-witt-triangle-phase-code-projective-distance.md) and [Hadamard's third-shell classification](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0a5ccd301396585b17fab8a07725c9b3027c76bd/sources/split-witt-triangle-code-low-weight-shells-exception-at-four.md). Write N=2^r, L=N/2−1, and P=(N−1)(N−2)/6. For r≥5 the first six positive report weights, with their phase changes modulo linear gauges, are:

| weight | unique minimum support | number |
|---|---|---:|
| L | one point | N−1 |
| 2L−2 | two points | binom(N−1,2) |
| 3L−6 | three points not on a line | binom(N−1,3)−P |
| 3L−2 | one three-point line | P |
| 4L−12 | four points containing no line | binom(N−1,4)−P(N−4) |
| 4L−8 | a line and a fourth point | P(N−4) |

In particular five-or-more point changes cannot mimic either four-point fault budget. Equal totals inside a shell still do not identify the named changed points.

## Point count plus a global Walsh cutoff

For a phase change f: F₂^r→F₂, take f(0)=0 and let S be a minimum support after adding any linear functional. Write k=|S|, T(S) for the number of whole projective lines contained in S, and W for the number of line reports changed. Counting point incidences and then pairs gives
```
W = kL − 2 binom(k,2) + 4 T(S) ≥ k(N/2−k).
```
The coefficient of T restores a whole line after its three pairs were subtracted. Each pair lies on exactly one projective line.

To exclude dense hidden alternatives, define g(x)=(−1)^f(x) and use the normalized Walsh transform ghat. There are exactly six ordered pairs (x,y) having x,y,x+y on each projective line, and the degenerate pairs never fail. Thus the failure probability of the [linearity test](https://www.sciencedirect.com/science/article/pii/002200009390044W) is 6W/N². By expanding in characters,
```
1 − 12W/N² = sum_a ghat(a)^3
             ≤ max_a ghat(a) sum_a ghat(a)^2
             = 1 − 2k/N.
```
The middle inequality uses the maximum **signed** coefficient, and the last step uses Parseval and distance to the nearest linear functional, not to an arbitrary affine functional. Consequently W≥kN/6.

If W≤4L−8=2N−12 then k≤11. For 5≤k≤11 the lower bound k(N/2−k) is concave in k, so the minimum occurs at an endpoint. Both 5(N/2−5) and 11(N/2−11) exceed 2N−12 for every N≥32. Thus k≤4. Two lines cannot fit in four points, so T is either zero or one for three and four points, giving the six rows. Any two supports of size ≤4 represent distinct classes: otherwise a nonzero linear functional would be supported on at most eight points, less than N/2. The counts follow from P lines and N−4 allowable extra points per line, without any further symmetry assumptions.

## Exact two-candidate window for the full bank

For r≥4, the first two positive distances are L and 2L−2, and only a single changed point attains L. For r≥5 this follows above. At r=4 and W≤N−4, the Walsh cutoff gives k≤4 (or use k≤5); the incidence lower bound excludes k≥3 in that range.

Let t wrong symbols and e flagged erasures affect the full named line bank. If L≤2t+e<2L−2, at most **two** phase classes are consistent with the received data. Any two candidates have distance at most 2t+e and hence differ by a single marked point. If three existed, subtract one candidate from the other two: they would be two different single-point changes, whose difference has weight 2L−2, a contradiction. Two candidates actually occur throughout this parameter range: take a minimum-distance pair, erase up to e of their differing symbols, and split the remaining differing symbols between the two candidates' lie budgets. Thus the candidate set is either unique or a single unresolved binary point, in an exact, not asymptotic, window.

This is a full-bank statement about the abstract triangle phase register. The higher-rank abstract examples are not assertions of corresponding physical boards, nor do they glue arithmetic frames.
