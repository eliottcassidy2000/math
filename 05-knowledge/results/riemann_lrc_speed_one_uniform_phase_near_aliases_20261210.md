# Near aliases for uniformly sampled speed-one Lonely Runner phases

Use the [dyadic census class](riemann_lrc_linear_size_grid_ambiguity_classes_20261210.md)
with `D=2^s`, `n=2D−1`, `M=2D²) and odd candidate `m<D`.
In the **original** one-gate, speed-one oracle, there are infinitely
many D for which two distinct candidates' counts disagree on only
`O(1/D)` of all phases. Thus independently uniform phases require
Ω(D) samples for bounded-error identification even on a known
two-candidate subproblem. This is **not** a lower bound for
queries with a chosen phase. In fact the whole divisor subfamily
exhibited below has a direct binary-search decoder using chosen
speed-one phases.

## 1. Runner parameters from a split of D+1

Take odd `r,m≥3` with `mr=D+1`; write `L=2D`. Work in
integer phase addresses modulo M, so the open excluded arc has
length L. First allow all odd addresses a whose signed residue
`b=mn a mod M` satisfies `|b|<D`. There are D such addresses,
since mn is odd and the signed interval contains D odd residues.
To recover the actual varying deleted set, omit the two addresses
with `a≡±1 mod L), by
[the one-deletion fibre law](riemann_lrc_one_fibre_bit_decoder_20261210.md).
All other contributions to the query count are known and common.

Here are those D addresses in increasing circular order, starting
at a small positive one. For `0≤k<D`, choose the integer
`j_k≡1−k mod 2` nearest to `mk/(D−1)`. Break endpoint ties
by `j_0=1`, `j_(D−1)=m−1`, and any interior ties arbitrarily.
Set
```
a_k=(2D+1)k+r j_k .
```
Indeed `n(2D+1)≡−1 mod M` and
`nmr=n(D+1)≡D−1 mod M`. Hence a_k is odd and its
residue is `−mk+(D−1)j_k`, of absolute value at most
D−1. Since neighboring targets for j differ by at most one,
`|j_(k+1)−j_k|≤3`. Therefore the a_k strictly increase:
`2D+1−3r>0` follows from `r≤(D+1)/3`. The first and last
are r and M−r exactly, so they all lie in the address interval
and are distinct. This accounts for all D addresses.

## 2. Uniform phases usually see only the constant background

Let `F_m(x)` count actual deleted atoms in `(x,x+L)` modulo
M; the ordinary gate count differs from it by a known baseline.
For any circular ordered set of points with gaps g, the measure
of starts x for which the length-L arc does not contain exactly
one point is at most `Σ_g |g−L|`. An empty arc sits in a long
gap, allowing at most `g−L` starting length. An arc with at least
two points has a consecutive pair in it, allowing at most
`L−g` starting length for that short gap. Equality endpoints
are null sets for uniform x.

Here the D−1 ordinary gaps differ from L by at most `1+3r`.
The last gap wraps around and equals `2r`. Removing the two
exceptional atoms can additionally change the profile on
starting length at most `2L=4D`. Consequently
```
measure{x∈[0,M): F_m(x)≠1} ≤ (7+3r)D.
```
If phases are uniformly chosen on the M-address grid instead,
the same estimate with O(D) extra addresses follows by counting
lattice points in the exceptional intervals (there are O(D)
such intervals, including endpoints).

Take `s≡5 mod 10` and the two fixed divisors r=3 and r=11.
Both divide D+1 because `2^5≡−1 mod 33`. The candidates are
distinct but a uniform phase separates them with probability
at most `56D/M=28/D`. On a rational time grid not divisible
by M, no phase can separate them, since all differing atoms
have reduced denominator M. On any divisible grid their
differences are exactly those analyzed here. With q uniform
phases the union bound gives success at most
`1/2+14q/D` on a uniformly random hidden member of this pair:
until a distinguishing phase occurs the same transcript
results for either candidate. Grid choices may be adaptive;
the bound still holds if each phase is conditionally uniform
given the preceding transcript. It does not apply to
algorithmically selected phases.

## 3. On the same subfamily, selected phases are efficient

For all the admissible divisors r, `j_1=0`; thus `a_1=L+1`
is one of the removed atoms. Also `j_2=1` for the large D
in this construction (indeed for all `D≥8` with m,r≥3).
So after a_0=r the next possible surviving address exceeds
`4D`, and the negative-side address `M−r` does not wrap
into arcs starting at `0≤x≤D). In that whole starting
interval the response is exactly
```
F_m(x)=1_(x<r).
```
Binary search on the sorted available r values recovers the
candidate using `ceil(log_2 K)` ordinary counts when this
divisor subfamily has K elements. In particular a single
placed phase, starting at x=3, separates the pair used above.
No claim about a logarithmic decoder for the entire dyadic
class follows.

An integer sweep of all step endpoints gives these exact
continuous-start lengths (unscaled a-address units):
```
D       profile disagreement     F_((D+1)/3)≠1     F_((D+1)/11)≠1
32                   320                    280                    472
32768             317760                 305816                 559960
```
At each tested layer the construction gave exactly D−2 distinct
surviving atoms for both candidates. The results illustrate
how sharply a poorly placed random measurement differs from
a meaningful selected threshold.
