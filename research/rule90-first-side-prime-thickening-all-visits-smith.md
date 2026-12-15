# All visits at the first odd side-prime thickening

The [first-band bad-prime theorem](https://github.com/eliottcassidy2000/math/blob/77f090c1df83e2e8785d922d2be7874e09cc9af3/research/rule90-odd-cycle-bad-prime-smith-first-p-visits.md) keeps a tame mode thickened by a factor p^r. At **r=1**, the complete Smith list for every visit count follows from the conductor between the trivial and primitive p-th-root charts. Let p be odd and not five, v≥1 the visit count in one tame block, s≥1 the Golden-root valuation, and e=p−1. Start with e slots
```
  max(0,ceil((v−i)/e))      for i=0,…,e−1.
```
At i=(v−1) mod e, subtract one from that slot. Then append a slot **vs+1** and sort. This gives all p slots, including zeros. In particular at v=p+1 the positive slots are 1 repeated p−3 times, 2 repeated twice, and (p+1)s+1 once. At side 91, M=40, p=13, the full profile is exponent 0 thirteen times, 1 seventy times, 2 twice, ≥5 six times (the last bucket is censored modulo 13⁵; see the uncensored list below).

## Proof: the conductor couples one distinguished coordinate

Use the tame block from the cited note and write R for the unramified splitting DVR, x for its order-p variable, O=R[ζ_p], and π=ζ_p−1. The integral order R[x]/(x^p−1) is exactly the fiber product
```
 {(a,b) in R × O : b≡a mod π}.
```
Indeed the two defining polynomial factors are x−1 and Φ_p(x); their sum ideal gives R/(p), and their intersection is their product, so the standard two-ideal exact sequence gives this equality. Parametrize the fiber product by coordinates (a,c), b=a+πc. If G(x) is the stack in that block, put A=G(1), B=G(ζ_p). Each visit contributes valuation s to A in R, and valuation one to B in O; each nonvisit is a unit in both. Thus v_p(A)=vs and v_π(B)=v. Multiplication by G has the following linear form in the chosen coordinates:
```
 (a,c) ↦ (A a, ((B−A)/π)a+B c).
```
Write B=π^v u with u a unit. Rescale the O-output by u^(-1). Its c-column lattice is then π^v O, while the new cross vector is π^(v−1)−A/(πu). The second term lies in π^vO, since e·vs−1≥v for odd p and v,s≥1. Column operations erase it.

Use the R-basis 1,π,…,π^(e−1) of O. Since its terms have distinct valuation classes modulo e, the ideal π^vO is the direct sum of coordinate ideals with exponents max(0,ceil((v−i)/e)). The surviving cross vector π^(v−1) is precisely p^q times the basis direction i=(v−1) mod e **up to terms in π^vO**, where q=floor((v−1)/e). To see the marked coefficient is a unit even though π^e/p need not be constant, divide π^(v−1) by p^q and note its valuation is i; all other basis terms have strictly larger valuation. They are in π^vO after restoring p^q. On that one coordinate the two-column presentation is therefore (A,p^q) and (0,p^(q+1)), up to units. Its Smith slots are q and vs+1, because vs≥q. This replaces its original slot q+1 with q and appends vs+1, as claimed.

## Side 91 receipt

At M=40 the six live tame components receive 14 visits (two components) or 13 visits (four components), so the uncensored high exponents are 15 twice and 14 four times, since s=1. The remaining tame component has 13 unit slots. The low slots are 1 seventy times and 2 twice. This agrees with the cited modular elimination replay at precision 13⁵; the conductor calculation resolves the six high slots it could not see. For r>1 there are more cyclotomic layers and the same two-chart presentation does not directly yield this formula.
