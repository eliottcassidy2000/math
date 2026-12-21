# The exact phase range of the ternary retirement rebate

Start from [the exact ternary lex rebate](shannon-erdos600-ternary-retirement-exact-lex-digit-rebate.md) in the sparse host for Erdős #600. Its normalized correction is D(u), evaluated along the dense phases u=3^{ {d log₃ 2} }. The exact accumulation interval is
$$
[-\log_3(3/2),0].
$$
The minimum is unique at u=3/2, the infinite ternary address 1.111… . The maximum is only the identified endpoints u=1 and 3. This specifies the liminf and limsup of the previously bounded O(2^d) term, not an unrestricted extremal statement.

## An exact ternary envelope

Let ψ be the earlier periodic cap (3x,1,3(1−x) on the three thirds of [0,1]). Set
$$
S(x)=\sum_{h\ge0}3^{-h}\psi(3^h x),\qquad
T(u)=\psi(u/3)+S(\{u\})/3 .
$$
Then D(u)=1−log₃u−T(u)/u. The elementary sharp envelope needed here is
$$
S(x)\le V(x)=3/4+(3/2)\min(x,1-x)\qquad(0\le x\le1).
$$
To check it, V(x)≥ψ(x)+V({3x})/3. On [0,1/6] the right side is 1/4+(9/2)x, and on both [1/6,1/3] and [1/3,1/2] it equals V(x); the other side follows by reflection. Iterate this one-step inequality and discard the uniformly vanishing remainder. At x=1/2 every cap is 1, so S(1/2)=3/2.

To find the lower endpoint, compare T(u) to f(u)=u(1+log₃((3/2)/u)). On [1,2], T(u)≤3/2−|u−3/2|/2. Since |f'(u)|<1/2 throughout [1,2] and f(3/2)=3/2, we have strict inequality T<f except at u=3/2, where equality holds. The derivative bounds follow at the endpoints from (3/2)√3<e<(3/4)3^{3/2}. On [2,3] the envelope bounds T by 2.25−u/2 through 5/2 and by 4.75−3u/2 afterwards. At 2,5/2,3 these piecewise affine values are 5/4,1,1/4, all strictly less than f at the corresponding arguments (compare powers of 4/3,5/3,2). Concavity of f gives strict inequality throughout this range. Rewriting T≤f gives D≥−log₃(3/2), as required.

To see the maximum is strict in the interior, write u=a+x, a=1 or 2 and 0≤x≤1. Decomposing the lex bank into a whole blocks and one remaining block yields
$$
uD(u)=xD(\widehat x)-\big[u\log_3 u-x\log_3 x-a(a-1)/2-a x\big],
$$
where the first term is zero at x=0 and otherwise \hat x is x rescaled by a power of three into [1,3]. The bracket is strictly concave in x>0. For a=1 its endpoint values are zero and 2log₃2−1>0; for a=2 they are 2log₃2−1 and zero. Thus the bracket is positive except at u=1,3. The existing D≤0 bound can therefore be equality only at those endpoints; both are attained by full cubes. The exact accumulation interval follows by continuity and density of the phases.

The same trinomial cap recursion thus gives both the lossless ternary blocks and the most expensive boundary. At that worst boundary every new digit keeps returning to the middle cap; finite-level Euler-style telescoping gives an exact envelope rather than a numerical search.
