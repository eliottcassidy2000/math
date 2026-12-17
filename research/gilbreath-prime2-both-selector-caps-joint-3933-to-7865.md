# Both terminal selectors force a joint 7,865-rank endpoint budget

The [flat joint Pascal mask](https://github.com/eliottcassidy2000/math/blob/d1a5f9c58a054ce21517a577a596021492482398/research/gilbreath-prime2-flat-joint-pascal-mask-and-rank-veto.md) treats one selected stride-two ribbon. The two certified selector banks are stronger **together**. On one hypothetical actual-prime first-failure route, their exceptional ranks must sum to at least **7,865** after depth 33,554,431. An endpoint contributes at most three to that sum, not four; many contribute at most two. Thus, after [dyadic packet mergers](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md), the same collar must satisfy **C+B≥2,622** (in particular at least 1,311 free odd clusters). The one-bank bound gave C+B≥1967. This is a necessary condition in the calibrated gap-census range, not an arithmetic exclusion.

## Both physical banks, not just the favorable one

Let P=8192, Q=2P, and H=floor(s/P), where s is the last earlier wall 1. On each low column the corrected terminal row is a polynomial in the high coordinate q of degree at most H. Physical complete rows have q in [0,H−1]. The pure bank evaluates f(2t); the mixed bank evaluates f(2t)+f(2t+1). By Lucas these select, respectively, the even and odd high Newton degrees:
```
V_0 binom(q,2a+e) = [e=0] binom(t,a),
V_1 binom(q,2a+e) = [e=1] binom(t,a).
```
In each case the polynomials obtained from the P low columns are linearly independent: otherwise the same column combination would vanish on the corresponding aligned [actual raw-prime selector bank](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md), which has full rank in every phase. This uses the usual first-failure interpolation from the anchored prefix; extrapolating the polynomial to the known raw anchor merely uses signed high indices and Lucas.

For H=2m, the two selected polynomial degrees are at most m and m−1; there are m complete physical reads in either selection. For H=2m+1, both degrees are at most m; there are m+1 pure physical reads and m mixed reads. Thus one evaluation loses no rank and the other loses at most one. Both sample only complete rows, before the potentially corrected endpoint. Their physical ranks sum to at least 2P−1. Taking K=2048 stride-two high differences in **each** bank costs at most 2K in the sum and kills the route terms through QK−1. This is the [same doubled depth cut](https://github.com/eliottcassidy2000/math/blob/728fe3154dc71eea9aa8d7c46c57c4ca4dc9076f/research/gilbreath-prime2-stride-doubles-terminal-corner-depth-cut.md); the extra initial Δ^P in the mixed bank can only help the cutoff.

The bound on terminal loss is L≤735 under the [published gap census](https://www.ams.org/mcom/2014-83-288/S0025-5718-2013-02787-1/S0025-5718-2013-02787-1.pdf). Subtract at most 3L+4 rank per bank for ordinary exterior atoms and costly turns. Use the flat low filter, dropping its final two columns separately on each side; it eliminates the global ternary remainder on the retained columns. The total free endpoint matrix rank required across the two banks is at least
```
2·(8192−2048)−1−2·(3·735+4)−4 = 7865.
```

## One endpoint across both selectors

After projection and flattening a ternary endpoint gives the pure submask matrix binom(c,E−Qt−v) for 0≤v≤P−3. In the mixed bank the extra Δ^P gives binom(c,E−Qt−(P+v)). They are therefore the **two halves of one width-Q mask**, at common high indices, except that the final two columns of each half are omitted. The fact that the two physical banks may have different row counts cannot increase their rank.

Write E=Qd+εP+r, c=Qs+δP+a, with ε,δ in {0,1} and 0≤r,a<P. A low submask of δP+a is κ if δ=0, and either κ or P+κ if δ=1, where κ is a submask of a. Its physical column is the residue of εP+r minus that submask modulo Q. There are only two possible high row factors (borrow or no borrow).

- If δ=0, at most one of the row factors appears in each half. With ε=0 the cases κ≤r and κ>r go to first and second halves respectively; with ε=1 they go to second and first halves respectively. Thus rank sum ≤2.
- If δ=1, when ε=0 the no-borrow factor can appear only in the first half; when ε=1 the borrow factor can appear only in the second half. The other factor can use both halves. Thus rank sum ≤3, not four.
- When a≤r, no κ>r is possible. Both halves are then individually rank at most one, even if δ=1.

All assertions follow from subtraction in the actual low digit, not from treating the two banks as independent packets. For the E=C+B endpoint terms left by dyadic merges, let U be the number with δ=0 **or** a≤r. The stronger necessary constraint is **3E−U≥7865**, with further savings possible from rank cancellations or repeated labels. Taking U≥0 gives E≥2622. Keeping a common endpoint across these two half-banks is exactly what produces the improved lower bound.

The archive transfers are the [hexagon/square distinction for genuine overlap](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923), the [named-partner two-shore clock](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc), and [the exact Ferrers carry boundary](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b). The arithmetic task is still to exclude the remaining address pattern for an actual consecutive-prime route, rather than to count it under a synthetic tape.
