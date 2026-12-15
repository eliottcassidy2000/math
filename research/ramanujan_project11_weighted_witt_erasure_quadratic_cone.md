# Weighted Witt erasure: exact quadratic and cubic blind sets

The [equal-label maximal-arity result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f600c5022d7987d71add5d60f6ea6cb7f23e87f5/sources/project11-genuine-odd-prime-witt-erasure-maximal-source-arity.md) extends to arbitrary unit labels. Let p>=7 be prime and 2<=q<=p-2. Take X_i=L+a_i b_i for Boolean b_i, positive unit representatives a_i and sufficiently large L divisible by p^3. Put Z=p sum X_i. In the relation p sum X_i-Z erase only the third Witt coordinate of Z. As in the linked fixture the intact scalar is zero. The altered scalar is f(s)=(s-s^p)/p mod p for s=sum a_i b_i: the Teichmüller lift mod p² is s^p mod p² even when s>=p.

Write P=prod a_i, S=sum a_i, Q=sum a_i² in F_p. The full Boolean alternating difference is
```
q=p-2:   P (3 S²+Q)/24
q=p-3:   P S (S²+Q)/48 .
```
All ones give 5/12 in the first case, but (1,1,1,2,4) at p=7 kills it with all labels nonzero. At q=p-3 zero-sum labels are always blind, for example (1,1,1,4) at p=7. Vanishing of the full difference means exactly that the altered scalar on this cube decomposes into functions of proper subsets; it does not mean that scalar is identically zero.

**Proof.** The alternating difference kills s and retains only monomials of s^p with every exponent positive. Each composition (n_i) of p contributes coefficient -p!/(p prod n_i!) = 1/(prod n_i!) in F_p, by Wilson. Thus the answer is P times the coefficient of t^(p-q) in prod_i(1+a_i t/2!+a_i² t²/3!+...+a_i^(p-q)t^(p-q)/(p-q+1)!). For t² collect one square or two distinct variables; for t³ collect one cube, a squared variable and a distinct one, or three distinct ones. Newton's identities cancel the cube-power sum, giving the formulas. The nonzero polynomials after dividing by P have total degrees two and three, so the blind fractions on the grid of unit labels are at most 2/(p-1) and 3/(p-1).

The [source first-stage premises](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L116-L151) are as in the equal-label construction: single factor Z, exponent k=p-1, all τ_i=1/4 and γ=1/4. The bounded changes of label leave the strict height margin unchanged for sufficiently large L, and Z remains divisible by p. This is a test for a modified evaluation at a marked point, not an assertion about a failure of intact membership.

**Replay.** At p=7 enumerate all 7,776 five-tuples and 1,296 four-tuples of units. For each, directly sum (s-s^7)/7 over subsets with sign (-1)^(q-|subset|), and compare to the formula. The blind counts are 1,320 and 366. For larger p, these counts can be found via q convolutions of the unit-weight packet (a,a²) in the additive group F_p², then summing on the relevant curve.
