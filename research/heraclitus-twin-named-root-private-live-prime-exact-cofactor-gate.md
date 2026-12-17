# When every live prime is private on a named twin root

This extends the [rough-prime visibility ceiling](https://github.com/eliottcassidy2000/math/blob/980dee235d2a37bef04217bba73abc478ed28687/research/twin-chowla-live-prime-visibility-ceiling-short-shores.md) and the [grounded-path law](https://github.com/eliottcassidy2000/math/blob/c635af6862a2bb9158c9749d7fd1015a5b44b9ce/research/gauss-twin-large-prime-grounded-path-full-conditional-law.md). A modulus large enough to rule out double-live rows also rules out reusing a live prime on opposite shores of *different* rows in the same named root. Thus the remaining one-live sector has exactly independent random signs, not just a concentration bound.

Fix odd q≥3 and r with q dividing r(r+2). Take odd starts in (X,2X], all congruent to r modulo q. Freeze the independent random prime signs at primes ≤Y or dividing q, where Y>sqrt(2X+2). A live prime can occur only to exponent one, and at most one live prime occurs on each shore of a row. Set T=(2X+2)/Y. Write u=gcd(q,r), v=gcd(q,r+2), so uv=q and gcd(u,v)=1.

## Exact cross-shore criterion

For a live prime p and odd cofactors a,b, write n=ap and m=bp−2. Then n and m are in the same named root r precisely when
```
u | a,  v | b,  (b−a)p ≡ 2 mod q.
```
The octave inequalities still have to be imposed. In fact the congruence already gives n≡m. The two divisibilities mean n≡0 mod u and n≡−2 mod v, identifying the named root uniquely. Necessity follows by inverting p. Thus a,b are distinct, gcd(q,b−a)=1, and q | ab. If the root is not prescribed and p is allowed to vary, the cofactor conditions are exactly q | ab and gcd(q,b−a)=1. The progression is p≡2(b−a)⁻¹ mod q. For fixed a,b with max(a,b)<2min(a,b), Dirichlet's theorem yields arbitrarily large prime solutions in some octave. The converse is about sharing a live prime, not about the other two numbers being frozen.

## Independence above the product gate

Here a,b<T, so an opposite-shore reuse requires q<T². On the same shore, distinct occurrences of p differ by a nonzero multiple of 2qp, and therefore cannot both occur if 2qY≥X. Consequently q≥T² and 2qY≥X make every live prime private. Also a two-live row would require u<T and v<T, contradicting q≥T². Thus every retained row has one independent live bit, and every other row is fully frozen. Any deterministic row selection preserves this conclusion, including squarefree quotient gates. In fact the whole argument about private bits also gives independence when double-live rows occur but every live coordinate is private.

In particular, for q comparable to X^(37/38), Y=X^α with fixed α>39/76, the random one-live sector on each named root is exactly independent, conditional on every frozen assignment. This does not combine all roots into one independence assertion and gives no cancellation in the frozen sector or for actual Liouville or Möbius signs.

## Sharp linear ceiling and a primitive witness

If Y≥(2X+2)/5, opposite-shore reuse is impossible on *every* named root q≥3. Indeed only cofactors 1 and 3 are then possible, and they cannot both give starts in the same octave for X≥3. The factor 1 gives a number >X and thus 3p−2>2X if its partner has factor 3; in the reverse orientation p−2>X makes 3p>2X. In the next band, (2X+2)/7≤Y<(2X+2)/5, only {3,5} can work, so q must divide 15. For actual sign independence in these linear bands the same-shore condition holds automatically for q≥3.

The constant 2/5 cannot be lowered uniformly. Take any prime p≡31 mod 45, X=(5p−1)/2, Y=p−1, q=15 and r=3. The starts 3p and 5p−2 share p. Both are one-live: the other endpoints 3p+2 and 5p−2 are divisible by 5 and 9, respectively, and their remaining cofactors are <Y. The ratio Y/X tends to 2/5. Choosing all frozen signs positive, these two rows coincide as random signs and their unit-weight sum has variance 4 rather than 2. At p=31 the starts are 93 and 153, giving the four named quotients 31, 19, 51, 31: all are squarefree, so the duplicate survives the primitive gates in this concrete instance. No infinitude of gated examples is needed for the sharp unconditional random-model ceiling.

Replay: 394,800 modular comparisons with odd 7≤p<200 prime, odd distinct a,b<32, and odd 3≤q<80 coprime to p, comparing the direct congruences with the product criterion. The sharp progression was also checked at 57 prime choices through p≤12000, with Y>sqrt(2X+2).
