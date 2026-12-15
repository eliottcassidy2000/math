# First Witt cut: an exact two-budget rule for split linear relations

This sharpens the [split-linear scalar LCM test](https://github.com/eliottcassidy2000/translations/blob/2cb4bd0706b577bedf0a7bc7adff8705ed1abd90/sources/project11_first_stage_split_linear_relations_scalar_lcm.md). Work in its rational first-stage setup (no old term), away from the bad frame primes. Use the full split Witt change of variables, denoting the relation slots by D and surviving slots by Y. Keep its equal-τ block assumption. The source [relationSpace and nullFiltration](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L135-L163) use two separate ordinary normalized weight budgets: one at most k for the chosen relation-input monomial (with weight at least one), and one at most k for its multiplier.

## Exact relation-product region

For any D,Y monomial let d,y be its standard normalized weights on the two groups of slots. The product of the relation space with the multiplier space is exactly the coordinate span of the monomials satisfying

```
d >= 1,       y <= k,       d+y <= 2k.
```

Necessity follows from the two separate budgets and the fact that every relation-coordinate polynomial is homogeneous in standard weight and uses only D after splitting. For sufficiency, if d<=k use the whole D monomial in the relation slot and the Y part as multiplier. Otherwise take a D submonomial of weight exactly k. The slot weights are powers of p^{-1} no larger than one: repeatedly group p copies of each small weight up to the next weight. If total weight is at least the integer k, at least k whole unit groups can be formed, and selecting k gives an actual submonomial. Its complement has weight d+y−k<=k. The selected independent relation coordinates suffice for all these monomials.

## Sharp scalar test in the projected-degree-preserving direction

Let U_f be the full factors, V_f their projections, and L the lifted ordinary LCM of the V_f in the surviving head coordinates. If a V_f is zero, the scalar is zero. Otherwise any nonzero projection H of a true fresh output is a multiple of L. It must already pass the two upper cuts. Additionally, for every f,

```
deg_1(H) + deg_1(U_f) − deg_1(V_f) <= 2k.
```

Indeed G=U_f B_f+R_f has deg_1 G<=k and deg_1 R_f<=2k, while H=V_f π(B_f) and weighted degree adds. In particular test this necessary inequality on L (whose standard degree is no larger). A sufficient test on L, beyond the two original cuts, is the same 2k inequality together with

```
deg_Y(U_f) + deg_1(L) − deg_1(V_f) <= k  for each f.
```

Use B_f=L/V_f, of degree at most k. The terms of (U_f−V_f)B_f all have D weight at least one by head Frobenius substitution, and the displayed bounds put them in the exact product region. This constructs separate legal memberships for the *same* L. Hence:

**If projection preserves Y-degree on each U_f, though it may lower total degree, the scalar vanishing test is exact in the reduced chart with the 2k debt cap.** Zero evaluation of L kills every projected output. Otherwise L itself witnesses nonvanishing precisely when it passes the original cuts and the 2k debt test. This works at all positive Witt depths because the degrees used on these head powers are normalized.

## Both budgets are needed at equality

Use the ordinary variables X,D, relation D=0, k=10, factors u_2=X+11 with exponent one and u_1 with exponent two. Compare two choices:

```
A: u_1=X+D^10
B: u_1=X+D X^9.
```

At p=11 both have projected LCM X² and full first-factor degree 20. The point (z,0), for z large and prime to 11, has coprime positive factor values z,z+11 in both cases. Taking τ=1/4 on both variables, γ=3/5 and J=4 log(z+11) meets the height margin for large z and controls the point and coefficients. The common L passes both cuts and has nonzero evaluation. These assertions and the following degree statements apply with the ordinary variables interpreted as the depth-dependent lifted head powers.

In A, surviving degree is preserved, so L really is a fresh witness. Concretely D^20 is split between two D^10 slots, and the term X D^10 also fits. This saturates 2k and falls outside the older k-only sufficient condition. In B, the full factor already has degree 2k. Any legal nonzero B_1 must therefore be constant by the total-degree bound. The term D²X^18 in U_1 B_1 exceeds the Y cap and cannot enter a relation product or the output cut. Thus B_1 must be zero, and every true fresh output has projection zero. The two examples have the same total debt and projected LCM, so the Y-axis cannot be discarded.

The split relation coordinates are essential to this argument. It neither flattens nonlinear Witt carries nor treats the old-stage term.
