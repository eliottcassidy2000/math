# Collatz first descent is invisible to every fixed-size order-aware motif deck

Use the shortcut T(n)=n/2 for n even and (3n+1)/2 for n odd. Fix a check size k≥1. For arbitrarily large lengths L there are two admissible parity words U,V of the same length L with:

- equal counts of every contiguous binary pattern of length at most k, and equal initial and terminal k-bit strings;
- equal counts of every **scattered** binary pattern of length at most k (ordered increasing choices of positions, not necessarily consecutive);
- positive starting integers that can share any prescribed odd congruence, and can be chosen arbitrarily close in ratio;
- first descent at a time depending only on k for V, but no descent through L for U.

This obstructs a size-only or local-motif-count descent rule, not a named, globally marked certificate. In particular, if a tournament puts one vertex at each address position and orients each edge by a fixed function of the two parity labels and their time order, then every induced tournament motif count up to order k agrees, even when the sampled vertices are kept in their relative order. The reason: the sampled binary subsequence determines all sampled arcs. The conclusion need not hold for absolute position labels, longer-range arithmetic marks, or named ordered overlapping charts.

## The recursive two-word construction

Use packets A=1^M 0^k and B=1^k 0^z, with z=k+ceil(k log₂(3/2))+1. Take M≥k so large that the log multiplier of A is greater than twice the absolute log multiplier of B. The explicit M=8(k+1) works, giving L=Θ(k·2^k), and M may also be arbitrarily large for each fixed k. Generate U_j,V_j by
```
U_0=A, V_0=B;
U_(j+1)=U_j V_j,  V_(j+1)=V_j U_j.
```
Take j=k. Each macro word has 2^(k−1) copies of each packet. Every packet starts with k ones and ends with k zeros. A window of size at most k lies either inside one packet or crosses one boundary, and all boundaries look identical to that window. This proves the contiguous claims including the equal endpoint strings.

For the scattered claims write E(W)=the ordered product of (1+X_b) over bits b in W, in the noncommuting polynomial ring over Z. The coefficient of a monomial is exactly its scattered count. The difference E(U_0)−E(V_0) has no constant term. If D=E(U_j)−E(V_j) starts at degree j+1, then E(U_(j+1))−E(V_(j+1))=[D,E(V_j)]=[D,E(V_j)−1] starts at degree j+2. This proves equality through degree k. The commutator can hide any fixed number of moments without hiding the first packet.

For a parity prefix w of length t with o ones, exact transport is (3^o n+C_w)/2^t, with C_w≥0, obtained by the two affine updates. Its homogeneous multiplier is the product of 3/2 on ones and 1/2 on zeros. A starts with ones and has no prefix multiplier below one. At every recursion level j≥1, splitting the macro word into successive two-packet blocks gives only AB and BA, and U starts with AB. Let g>0 be A's log gain and −b<0 be B's log gain. In the initial AB all partial multipliers are at least one and its final log gain g−b>b can pay a leading B in any later BA. Each later pair itself adds the same positive g−b. The lowest point of a B prefix is its endpoint (or the entrance). Thus no accumulation of a separate budget per B is needed. Therefore every prefix on the U side has multiplier at least one. On V the first packet is B, and the first multiplier below one occurs at k+floor(k log₂(3/2))+1. At that one cut, taking the seed sufficiently large makes the negative homogeneous contribution outweigh C_w/2^t. All earlier steps have multiplier at least one, so this is the first drop, for sufficiently large seeds in the word's cylinder.

Finally, a length-L parity word fixes exactly one start residue mod 2^L: once the first j bits fix a residue mod 2^j, adding 2^j increases T^j at that start by the odd number 3^o, choosing the next parity. Each cylinder can therefore be combined by CRT with the same prescribed odd residue (or any fixed compatible list of odd table marks). Because these two CRT classes have the same period, choose representatives within one period of one another and arbitrarily large, proving the ratio claim. The common initial k bits give the same mod 2^k read as well. At k=3,M=40 this gives 208 bits; V drops at step five while U has no drop in the tape. At k=5,M=48 the 1,072-bit pair agrees even on all five-position scattered reads; V drops at step eight and U has no drop in the tape.

## What to keep when moving from triangle to pentagon

A triangle suffices to check exact composition of two named affine transports: (a₂,b₂)∘(a₁,b₁)=(a₂a₁,a₂b₁+b₂). A pentagon is useful when gluing charts adds genuine overlap data, as in the [Petersen face books](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/face-xor-and-petersen-pentagon-books.md); it is not a repair if it merely counts one more kind of small parity motif. The cycle C₅ already occurs in the degree-two Moore graph; restricting to five positions does not by itself import the degree-three Moore overlap structure.

A directly usable replacement is a *named cut*: keep the integer n, a parity-valid path to this cut, and its exact signed slack (2^t−3^o)n−C_w. Positive slack certifies a strict drop. An odd-ring wedge can verify a congruence for the carry, but the sign needs an exact representative: e.g. an independent bound |slack|<M/2 and a congruence modulo M suffice via the centered lift. Compare [literal table overlap versus common quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/literal-overlap-versus-ring-quotient-collatz-seams.md). The result explains what the additional tournament vertices must retain; it does not force such a cut on every positive orbit.

## Correct composition when the start baseline is frozen

A recent [independent motif construction with a scalar threshold proposal](https://github.com/eliottcassidy2000/abstract-structures/blob/a3bd19515c7b4182e19b2d8386005df5ab41d879/concepts/guarded-computation/collatz-marked-tournament-motif-blindness-and-composable-wedge.md) makes a useful distinction: the scalar threshold for a single packet is exact **against its own entrance**. It cannot simply be pulled back and interpreted against the original entrance. For parity U=1 then V=10, the actual seed 3 follows 3→5→8→4. The V packet drops below 5, but the concatenation never drops below 3. In particular the single-packet thresholds are infinity and 1; pulling 1 back through U gives 1/3 rather than the correct concatenated threshold infinity: every prefix of 110 has homogeneous multiplier above one.

A composable exact record is instead (F_W,L_W) where F_W is its endpoint and L_W(x) is the lower envelope of the nonempty prefix affine height maps. For two legal composable packets,
```
F_UV = F_V ∘ F_U,
L_UV(x) = min(L_U(x), L_V(F_U(x))).
```
This pointwise formula is associative and keeps the *same* target throughout. Equivalently the region R_W={(x,y):L_W(x)<y} is the union of strict prefix-drop half-planes, where y is an independently marked target; gluing pulls back (x,y)↦(F_U(x),y), not (x,y)↦(F_U(x),F_U(x)). Evaluate only at y=x at the original anchor. On positive inputs the lower hull of the prefix lines suffices: any line dominated over the full positive domain can be retired, and F_U maps positive inputs into that domain, so retirement is stable under this composition. For a single fixed seed or a single named cut there is no need to store the whole hull. Proving uniform existence is separate.
