# Three slots are exactly enough for unbounded fixed-moment radix

The [four-slot rational circle](https://github.com/eliottcassidy2000/math/blob/5d6c16f2733d89a4bb604b97a14d3652a4e61bfc/research/pollock-rational-circle-four-slot-banks-sublogarithmic-coverage.md) needs only three coordinates. For t in [0,1/10] put u=(1−3t²)/(1+3t²), v=2t/(1+3t²), so u²+3v²=1. Set

    x(t) = (3+u+v, 3−u+v, 3−2v).

All three coordinates are positive and distinct: u>0.9 and 0≤3v≤0.6 order the coordinates first, third, second. Sum is 9 and sum of squares is 29. The sum of cubes is 99+6v(1−4v²), from the zero-sum centered coordinates and their product; it increases with derivative bounded above and below by positive absolute constants on this arc, since v' = 2(1−3t²)/(1+3t²)² and 1−12v²≥0.52.

Sample t=i/(10k), i=0,…,k. Clear all denominators once, by D=Π_(i=0)^k (100k²+3i²). Now all triples lie on the exact same integral (S,Q) fiber. For T(x)=(x³−x)/6 their output chain has width W asymptotic in order to D³ and each step asymptotic in order to D³/k, by the derivative bounds. Thus its effective radix is Θ(k). Two slots cannot have even two different outputs at fixed first and second moments: they fix both elementary symmetric polynomials, hence the unordered pair. So three is the exact minimum.

## Distinct intervals and end-of-ladder height

For large desired interval length M take k=floor(sqrt(log M)). We have log D=O(k log k). Start with a fixed distinct bank, such as [the six-slot, radix-67 bank](https://github.com/eliottcassidy2000/math/blob/158a53c0c453d46a1062818ce62121a4e53fd43a/research/pollock-six-slot-fiber-ladders-and-crt-marked-scale.md), until its interval length first reaches 8g, where g is the maximum three-slot gap. (The earlier radix-13 bank supplies its finite seed.) This costs O(log D) slots and has total index O(D).

At each new rung choose scale floor((L/g)^(1/3)), unless it would reach M; at the final rung use the smallest scale that does reach M. The overlap formula is L'=L+Ws³, so nonfinal rungs grow by a ratio at least 1+W/(8g). The final interval has length O(M): its minimal dilation is ceil(((M−L)/W)^(1/3)), giving L'≤L+8 max(W,M−L). Here W only grows as exp(O(sqrt(log M)log log M)), far below M. There are O(log M/log log M) rungs and O(log D) bootstrap slots, giving O(log M/log log M) slots overall. The positive index bound of a new block before translation is O(Ds)=O((L'−L)^(1/3)), because W is of order D³. Translation above the previous maximum preserves all output differences and gives distinctness across blocks. The geometric growth of lengths implies an O(M^(1/3)) total index cost even with these translations: the earlier block-width contributions occur with linearly increasing multiplicity going backwards, which is absorbed by geometric decay. The bootstrap width contributes O(D log M)=o(M^(1/3)). The last rung may grow by less than the geometric ratio, but then costs at most one further copy of the previous width plus O(M^(1/3)).

The input phase can also be prescribed at each rung for fixed CRT modulus, by raising the bootstrap to g(2P)³ and choosing the maximal allowed scale below the threshold, or the minimal allowed scale at the last rung if that reaches M. The same estimates hold. No fixed total number of summands or prescribed interval follows.
