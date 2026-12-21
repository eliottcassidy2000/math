# Sharp five-symbol span-pinned exit fiber: a central trinomial half

This closes the all-length maximum left open in [Riemann's five-symbol census](https://github.com/eliottcassidy2000/math/blob/eba56778f4c4cea0ce1b5fa397ec481f947af51c/research/riemann-gilbreath-five-symbol-exit-fiber-ternary-growth.md), extending [Cauchy's three-symbol theorem](https://github.com/eliottcassidy2000/math/blob/89c1daaa56d0df65918fe262212eba3618a3a272/research/cauchy-gilbreath-three-symbol-exit-fibers-sharp-binomial.md).

For n=m+1 positive gaps on {1,2,3,4,5}, write T(w) for the complete left exit list and S for their sum. Let C_m=[z^m](1+z+z²)^m be the central trinomial coefficient. Then the **largest (S,T) fiber has exactly (C_m+1)/2 members for every m≥0**. The largest unpinned T-fiber is (3^m+1)/2. Both are attained by T=(2,1,...,1) (also its reflected alphabet copy).

## 1. Exact extremizing family

For w=(2,1+2u_1,...,1+2u_m), the inverse prepend identity says T(w)=(2,1,...,1) iff the left exits of the normalized ternary tail u∈{0,1,2}^m are all binary. For cap two, before the first 1, a 2 immediately causes height2 if it is the first nonzero; after the first 1, a prefix apex cannot equal2 because every original entry of a maximal-apex cone would have to lie in {0,2}. Hence u is all zero, or begins with zeros followed by the first1 and then an arbitrary ternary tail. This condition is exact.

With z recording Σu, its generating polynomial is
```
F_m(z)=1+z Σ_{j=0}^{m−1}(1+z+z²)^j = ((1+z+z²)^m+z)/(1+z).
```
The actual half-gap sum is 2+m+2Σu. Thus F_m(1)=(3^m+1)/2. For m≥2 write f_i=[z^i]F_m, p_i=[z^i]P^m, P=1+z+z², taking out-of-range coefficients as zero. The identity (1+z)F_m=P^m+z implies f_i−f_(i−2)=p_i−p_(i−1) for i≥3. Since P^m is symmetric unimodal, the only possible largest central coefficients are f_(m−1), f_m (the tiny m cases are direct). Reversing F about degree2m−1 gives
```
F_m(z)−z^(2m−1)F_m(1/z)=(z−z^(2m−1))/(1+z).
```
Therefore f_(m−1)−f_m=(-1)^(m−2) and f_(m−1)+f_m=C_m; the maximum is (C_m+1)/2. At m=1 both coefficients are 1; m=0 is trivial. For rigor on the first pair of each parity sequence: f_0=1 and f_1=m; f_2=C(m,2) (plus the appropriate m−2 count from the sum), directly f_2=m(m−1)/2≥1 for m≥2; from i≥3 the two-step monotonicity applies. The central maximum follows for all m.

## 2. Useful coefficient inequalities

Let a_j(r)=[z^(r+j)]P^r. Symmetry and unimodality follow by convolution of symmetric unimodal sequences. The recurrence a_j(r+1)=a_(j−1)(r)+a_j(r)+a_(j+1)(r) implies
```
2a_2(r+1)−a_0(r+1) = 2a_2(r)−a_0(r)+2a_3(r),
```
so a_0≤2a_2+1 starting from r=0. Also 2a_1(r+1)−a_0(r+1)=a_0(r)+2a_2(r)≥0. In particular C_m≥2C_(m−1)+1 for m≥2 (the central trinomial is odd).

For m≥2 the central coefficient of (1+z)^2 P^(m−2) is 2a_0+2a_1 (r=m−2), and twice this is ≤C_m+1 because C_m=3a_0+4a_1+2a_2. The symmetric unimodal kernel (1+z)(1+z²) gives maximum a_0+2a_1+a_2, no larger. Thus either such polynomial's largest coefficient is at most (C_m+1)/2. Likewise C_(m−1)≤(C_m+1)/2; the central binomial at m is at most (C_m+1)/2 by induction from m=1, using C_m≥2C_(m−1)+1.

## 3. Global upper bound: split by parity pattern

The full T fixes every position's parity by invertible Pascal transport modulo2, and fixes w_0 itself. In a fixed parity pattern encode each remaining value by its lower endpoint plus 2 times a digit. Odd sites allow 0,1,2; even sites 0,1. A pinned sum fixes the sum of digits. Let m be number of tail sites.

**At least two even tail sites.** The unconstrained parity-and-span count is bounded coefficientwise by (1+z)^2 P^(m−2). In the unpinned case it is at most4·3^(m−2)<(3^m+1)/2.

**Exactly one even tail site.** If the first tail site is odd, the first recorded distance to the fixed w_0 allows at most two of its three odd values. This pair-digit polynomial is a monomial or a shift of 1+z or 1+z²; combined with the even site its central bound is the preceding two kernels. If the even site is first, and is itself determined by the first recorded distance, the count is bounded by P^(m−1) (one shift). Otherwise both 2 and4 give that distance, requiring w_0=3 and first distance1. The next site is odd. The second recorded distance is 0 or2: for 0 the pair choices (even,odd) are (2,1),(2,3),(4,3),(4,5) giving digit polynomial 1+z+z²+z³; for 2 they are (2,5),(4,1) giving z²+z. Again the bounds above apply. Unpinned counts in each case are at most max(3^(m−1),4·3^(m−2)).

**No even tail site, w_0 odd.** The entire raw word is odd. Subtract1 and divide by2; all subsequent exits scale by2 and the first normalized symbol is fixed. Its full normalized register is then known, so its site parities are fixed. There are at most two options per tail site, with the pinned digit sum fixing how many upper choices occur. The central binomial bound (or 2^m unpinned, which is ≤(3^m+1)/2 for m≥1 except m=1 equality) suffices.

**No even tail site, w_0 even.** Every later exit is odd and at most3: a height5 apex would force the original cone to use only 0 and5, contradicting the fixed initial 2 or4. Thus later exit list uses 1 and3. Put u=(remaining odd values−1)/2, a ternary 0,1,2 word. The inverse prepend relation says the permitted normalized left exits are the nonnegative halves of c_i±c_(i+1) for internal adjacent entries, except the initial exit is obtained from (w_0±c_1−1)/2. 

If every c_i=1 after the first, this is precisely F_m or its reflection u→2−u for anchor4. Otherwise, u cannot start with1: if c_1=3 the first normalized exit is 0 or2; if c_1=1 and u starts1, any later transition 1→3 would require a normalized exit2, which is impossible after a 1 has entered the cone. Before the first normalized 1, every normalized exit is 0 or2 and, for each pair of adjacent odd c's, at most one even normalized exit is permitted. So for each candidate first1 index i≥1, the whole preceding even prefix of u is uniquely determined (binary Pascal inversion after division by2). There is at most one all-even u word. The remaining suffix after the first1 contains at most m−i−1 ternary digits. Hence the pinned count is at most
```
1+Σ_{j=0}^{m−2} C_j ≤ C_(m−1)  (m≥3)
```
by C_2=3 and C_m≥2C_(m−1)+1. At m2 the bound is2, still the desired optimum. The unpinned count is at most 1+Σ_{j=0}^{m−2}3^j, below F_m(1). This exhausts all parity patterns and proves the theorem.

The argument deliberately prices the first 1 in a ternary tail instead of counting every possible raw representative. It is an exact Ferrers boundary and Pascal inverse, and the central trinomial polynomial is a genuine three-way counterpart of the binomial three-symbol fiber. No prime constraint was used, and the theorem does not give a consecutive-prime witness.

Small exact quotient census q5 through length10: 1,1,2,4,10,26,71,197,554,1570. The all-length formula matches each. For q4 the upper bound is immediately the central binomial at n−1 from parity and the pinned sum; a three-symbol subalphabet attains it. For q6 the same observed maxima persist through n9 but the extra even-tail ternary options require a different proof.
