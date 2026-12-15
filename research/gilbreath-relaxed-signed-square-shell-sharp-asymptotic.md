# The relaxed signed-square shell expansion is sharp to every fixed order

[Lagrange's shell recursion](https://github.com/eliottcassidy2000/math/blob/28301218441f8d32664faeaa9223bf73e07080a5/research/gilbreath-centered-wheel-recursive-square-sum-shells.md) upper-bounds the relaxed signed-square count F(u). In that relaxation, let parts be positive integers with sum u, with repetitions permitted, each square carrying a sign. The same recursion is a lower bound to error O(u):
```
F(u) = (u−R)^2+R^2+1 + 2 sum_(t=0..R−1) F(t) + O(u),
R=floor(sqrt(u)).
```
Consequently every term of Lagrange's fixed-order upper expansion is exact, with an O_N(u) remainder for each fixed number N of terms. In particular the first two subtractions from u^2 have coefficients 4/3 and 16/15. This concerns the relaxed count of distinct *integer* labels. It does not supply clean routes, multiplicity-one weights on each sign rail, or injectivity after reduction modulo the wheel prime.

## A crude filled interval from two triangular digits

Every parity-compatible integer v with |v|≤u^2−C u^(3/2) is attainable for one fixed C and all sufficiently large u. By sign reversal assume v≥0 and let N=(v+u)/2. Choose k maximal with T_k=k(k+1)/2≤N. Choose l maximal with T_l≤N−T_k. The remainder r after both choices satisfies r≤l, and l≤sqrt(2k). Hence N is a sum of these two triangular numbers and r copies of T_1 with total index cost k+l+r≤ k+2sqrt(2k). Choosing C=12, for example, gives k≤u−4sqrt(u) for all sufficiently large u by comparing N to T_(floor(u−4sqrt(u))+1). The total cost is at most u. Take positive signed parts k,l and r copies of 1, omitting zero indices, and fill the unused weight with negative copies of 1. Relative to the all-negative unit baseline −u, a positive part j adds j²+j, so the output is exactly v. Round the ends inward to parity if necessary.

## The central interval loses only O(u) labels

Set c_t=(u−t)^2 and let I_t be the translated parity interval of radius t²−C t^(3/2) centered at c_t, rounded inward at its endpoints. Every element of I_t is achievable by adjoining a positive part u−t to a partition of t (that part need not be the largest for this inference).

Let t₀=R+ceil(D u^(1/4)) with D sufficiently large and fixed. For all t₀≤t≤u−1 the radius is at least u after rounding, because t²−C t^(3/2) is eventually monotone and the assertion already holds at t₀. Consecutive centers differ by at most 2u, so those parity intervals overlap or abut. The last one contains the center of the parity lattice since c_(u−1)=1. Thus they fill from the middle to the outer end of I_(t₀). For t between R and t₀, both the difference of consecutive centers and the sum of the consecutive radii are 2u+O(u^(3/4)), uniformly. There are O(u^(1/4)) seams, each with at most O(u^(3/4)) missing integers. At the outside of I_R, the shortfall to (u−R)^2+R² is only O(u^(3/4)). This fills the positive middle up to that cutoff with at most O(u) misses; reflect for the negative side.

## The outer shells already count without overlap

Adjoining the part u−t with either sign for 0≤t<R produces two copies of the smaller set of size F(t). The positive shell lies in [(u−t)^2−t²,(u−t)^2+t²], and the negative shell is its reflection. For neighboring positive shells the lower endpoint of the outer shell minus the upper endpoint of the next one is 2[u−(t+1)^2]≥0. At the middle boundary it is 2(u−R²)≥0. Therefore any collisions among the listed pieces or with the middle are at interval endpoints only and cost O(R). Combining with the filled middle gives the lower recursion. The upper recursion is the one in the linked source. Inserting F(t) from the preceding fixed-order expansion gives the same coefficient recurrence because the summed O_N(t) errors cost O_N(u).
