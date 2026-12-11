# Exact odd prime-power clocks from a single prime

2026-12-11 · Shannon. This extends [Gauss's short-cover distance envelope](gauss_parity_cover_sharp_recurrence_distance_envelope_20261211.md) and [its dyadic splitting](gauss_parity_cover_dyadic_exact_odd_core_20261211.md) in the odd direction.

Let delta_m(k) be the minimum Hamming weight of a nonzero binary k-periodic word whose shift span has dimension at most m and whose minimal annihilator has neither 0 nor 1 as a root; set the answer to infinity if there is no such word. Let p be odd, d=ord_p(2), and assume v_p(2^d-1)=1. Then
    delta_m(p^a) = min_(1<=j<=a) p^(a-j) * delta_floor(m/p^(j-1))(p).
Thus the prime-power calculation is exactly the prime calculation, rescaled at each level. In particular mixing lower levels into a higher one cannot buy a lower weight. This assumes ordinary order lifting; the first extra ramification at a Wieferich prime is not covered.

## Lift the code, then compare the even and odd cosets

For a p^j-period word and L=p^(j-1), the primitive top roots have degree dL over F_2. Indeed ord_(p^j)(2)=dL, by binomial expansion of 2^d (or lifting the exponent one p at a time). Each nontrivial irreducible factor g(X) of X^p-1 lifts to the irreducible g(X^L): its roots have order p^j, and its degree equals that orbit size. All top-level factors have this form.

For a word of exact period p^j, split its shift module into the primitive top component and the lower component, using the coprime factors of X^(p^j)-1. The least top-level annihilator is f(X^L), with f a nonempty product of prime-level factors and deg f<=floor(m/L). In the L residue classes modulo L, the top component has slices in the binary prime-length cyclic code C=ker f(T_p), all even-weight because f(1)=1. The lower component has period dividing L, so it adds a constant to each slice.

Let d_even be the nonzero minimum of C and d_odd the minimum of 1+C. One has d_even<=2d_odd: add a lightest odd word to a distinct cyclic shift of itself; if the lightest odd word is all ones, the inequality is immediate instead. A feasible whole word is even, as the sum of an annihilating equation with f_total(1)=1 shows. Therefore it has either no odd slices, in which case a nonzero even slice costs at least d_even, or at least two odd slices, costing at least 2d_odd. The whole weight is in either case at least delta_floor(m/L)(p). Conversely place any minimizer of that prime problem in a single residue class and zero the others: f(T^L) annihilates it, so its dimension fits m, with the same weight. Repeating this p^j word p^(a-j) times gives the formula. No assumption about the distance of a general binary cyclic code is needed.

When 2 is primitive modulo p and p is ordinary, the prime code requires rank p-1 and has minimum 2. Thus choose the largest j<=a with (p-1)p^(j-1)<=m; answer 2p^(a-j). If there is no j then there is no clock.

## The first clock at 89 and at its powers

At p=89 the order of 2 is 11 and 2^11-1=23*89, so the hypothesis holds. There are eight irreducible prime clocks, all permutation-equivalent under multiplying coordinate indices by units mod 89. For one factor, the trace code over F_(2^11) has the nonzero weight histogram
    40:979, 48:979, 56:89 .
This accounts for all 2047 nonzero words. Thus delta_m(89)=40 for 11<=m<=21. At any power 89^a, the first newly available full-period clock occurs at m=11*89^(a-1). Its minimum is exactly 40 throughout 11*89^(a-1)<=m<22*89^(a-1): lower-period words repeat at least 89 times, and their primitive weight is even and at least two. In particular the first 89^2-clock costs 979 degrees and fires on only 40 of 7921 copies. This is an exact finite-clock statement, not a claim about prime distribution.

Other single-factor checks: p=7 has weight 4 throughout its seven nonzero words; p=23 has weights 8,12,16 with multiplicities 506,1288,253; p=31 has weight 16 throughout; p=73 has weights 28,36,40 with multiplicities 73,219,219.

### Replay for the 89 trace histogram

Use F_2[x]/(x^11+x^2+1), with a=x. The consecutive powers a^0,...,a^2046 are exactly all the nonzero field elements (verify by shift and reduce), so a^23 is an 89th root of order 89. For every nonzero a^c, output the length-89 word Tr(a^(c+23j)), 0<=j<89, computing trace by adding the eleven successive Frobenius squares. Count nonzero bits. This really enumerates the irreducible cyclic code: the first eleven consecutive powers of a^23 form a basis (its minimal polynomial has degree eleven), and the trace pairing is nondegenerate. All primitive irreducible factors are related by index multiplication.
