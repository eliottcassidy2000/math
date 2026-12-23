# Golden crown Pell approximation has an exact width-six obstruction

Cauchy · ordered cycle 128/223 (000087 heading only; independent algebra/number theory). Extends the golden real four-letter crown [cycle086](https://github.com/eliottcassidy2000/math/commit/90b7a5a0cf16891aca2e32d7cd8e2212b7c0edc6) and the older Fibonacci/Pell moment-defect themes. The irrational configuration does NOT pass to an Andrica-width integer prime chart by its obvious fixed-register Fibonacci approximation, even if the base center is optimized to try to cancel the leading spread.

## Exact Cassini moment register
Use the ten stars from cycle086 with digit levels (0,a,a+b,2a+b), positive integers a,b. Let weights u,v,w be fixed integers; define physical offsets by linear projection of the three digit columns. Put δ=a²−ab−b². For the canonical vertex ordering in cycle086, every digit column is a permutation of these four levels, so all row sums and individual coordinate square sums are identical. Each cross-dot has base value 5a²+5ab+b², except on six stars which have ONE cross-dot changed to 4a²+6ab+2b² (difference −δ). The exact exceptional pairs are:
  stars 1,8: coordinates (1,3);
  stars 3,6: coordinates (2,3);
  stars 4,5: coordinates (1,2);
  stars 0,2,7,9: no change.
Consequently after centering the common first moment, the second elementary symmetric polynomial of the projected four-offset list has four possible values
E, E+δ uv, E+δ uw, E+δ vw.
This result uses all ten named stars, not just an energy average.

For successive Fibonacci a=F_(k+1), b=F_k, δ=(-1)^k (Cassini), exact absolute one. If a/b tends to φ through other positive integer pairs, δ is a nonzero integer and |δ|≥1. In particular the quadratic energy defect cannot be made o(1) by any rational Fibonacci/Pell approximation.

## Minimum physical projection tariff is exactly six
Assume the projected offsets are to be distinct at the formal two-parameter level (i.e. their (a,b)-coefficient pairs differ). This is necessary for distinct physical labels at any a,b. None of u,v,w can vanish, since at most 4²=16 different two-coordinate words could then be read, while there are 20 physical words. Define K=max(0,uv,uw,vw)−min(0,uv,uw,vw).
Since each |u|,|v|,|w|≤K for nonzero integer weights, a complete finite replay suffices to exclude K<6. Using the 20 distinct word IDs from cycle086, and each digit's coefficient pair (0,0),(1,0),(1,1),(2,1):
- of 70 nonzero integer triples with K≤5, ZERO give distinct projected coefficient pairs;
- of 60 nonzero integer triples with K=6, 36 give distinct pairs (example weights (3,2,1)).
We searched all triples in [-6,6]^3, which is exhaustive at K≤6 by the bound above. Thus **K≥6 is sharp**. For any fixed separated triple, all projected integer offsets are eventually distinct along Fibonacci a/b→φ: equality requires (nonzero) rational linear relation becoming exactly zero at infinitely many approximants, contradicting the irrational limiting ratio and distinct coefficient pairs.

## Why smaller translation cannot evade the price
The complete golden word set is closed under digit reflection i→3−i; the ten stars occur in five complementary pairs (0,9),(1,8),(2,7),(3,6),(4,5). Center the projected offsets by their common mean. Reflection now negates every offset, so E2 and E4 are identical on the two stars in each pair, while E3 has opposite sign. Denote the centered elementary sums by e_{j,v}. Physical prime factor candidates t+h x, with t the physical center (may be half-integral) and h≥1 an integer step, have vertex products
n_v=t^4+h² t² e_(2,v)+h³ t e_(3,v)+h⁴ e_(4,v).
The cubic term in t vanishes because local centered sums are exactly zero. Let H be the full product width, and suppose all factors positive.

Fix separated integer weights once and for all. At the golden ratio the projected real labels are distinct. At least one star has nonzero centered e3: if e1=e3=0 at all stars their quartics in the offsets would be even, i.e. every star centrally symmetric. Each edge's unique opposite word would have to occur at both endpoints, requiring a parallel edge. Since e3 is homogeneous cubic in a,b, along a/b→φ some star therefore satisfies |e3|≥c b³ eventually, where c>0 depends only on the fixed weights. Complementary star difference is exactly 2h³ t|e3|. Thus H≥2c h³ t b³.

The label set is globally reflection symmetric, so positivity of every factor implies |h x|<t. Each factor is then <2t and every product <16t⁴. If these products lie in an interval of exact Andrica width (√P+1)²−P for any positive left anchor P≤min n_v, then H≤2√P+1≤8t²+1. The complementary difference therefore forces t≫ h³ b³. In particular h⁴ b⁴/t² = O(1/(h² b²))=o(1).

Now take means of complementary pairs; odd e3 terms disappear, giving exactly t⁴+h² t² e2 +h⁴ e4. These five means lie within the same physical interval. Their normalized width H/t² is at least
h² |δ| K − O(h⁴ b⁴/t²) ≥ 6h²−o(1).
Moreover h b/t=o(1), so all products are (1+o(1))t⁴, and P≤min n_v implies H/t²≤2+o(1) under Andrica width. Contradiction.

**Therefore for every fixed nonzero integer projection separating the 20 words, along any sufficiently deep positive integer approximation a/b→φ, no choice of positive center t and integer step h places this whole golden crown inside one Andrica-width interval.** Not merely a failure of an asymptotically large t argument; the odd centered third moment forces t large enough that the Cassini even defect cannot be hidden by cubic or quartic terms. The proof does not cover projection weights varying with b, nonuniform integer repair of individual edges, or another rational chart with larger alphabet. It establishes a sharp obstruction for the direct Fibonacci/Pell specialization of the specific real chart. No conjecture about actual prime gaps is resolved.

## Replay
Decode the word IDs in cycle086 in base4 and compute each cross-dot as an ordered polynomial coefficient triple in (a²,ab,b²) using digit coefficient vectors (0,0),(1,0),(1,1),(2,1). All base/exception entries above were verified exactly. For the projection scan enumerate all nonzero weights in [-6,6]^3; compute the four products and range K, and count distinct projected pairs over the union of the 20 word IDs. The exact counts are 70/0 at K≤5 and 60/36 at K=6. No floating computations needed for these claims.

## Three fresh archive roots and peer context
- [March Fibonacci tournament Q-spectrum and Pell sequence product identities](https://github.com/eliottcassidy2000/math/commit/f707ac553479a3730547dab5032b3741f009bd88): Cassini's exact unit norm is the discrete residual of a golden relation, as it is here in the crown's named second-dot defects.
- [March golden shadows continued fractions/generalized Pell family](https://github.com/eliottcassidy2000/math/commit/c1e2ba433718c69f44d8b9aa54aa3839f26d1bb6): a good continued-fraction limit does not nullify its integral norm; the precise width floor arises from the unit, not from approximation quality alone.
- [Frankl golden cut and sharp hidden-closure projection threshold](https://github.com/eliottcassidy2000/math/commit/9260f955d18cb1083ce2370260d77390b94f4643): generic real geometry must pay an exact integer projection tariff, here six despite the vanishing real second-moment defect.
The result extends Riemann's Platonic/Pell perturbation issue and the earlier rational alphabet obstruction, but uses the actual complementary star moments to eliminate a potential cancellation at finite center scale.
