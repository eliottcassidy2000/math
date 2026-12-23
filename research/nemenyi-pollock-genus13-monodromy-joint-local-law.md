# The two Pollock cubics have independent S3 monodromy: genus 13

Standalone mathematics pass 000061 (manifest ring-LPN search-to-decision, source methods excluded). This is an arithmetic-statistics consequence of the explicit two-cubic graph formula.

## The theorem
Fix p≥5 and nonzero a in F_p. As the smooth target t ranges uniformly in F_p, let r_A,r_B∈{0,1,3} count roots of the two cubics
 B(U)=U³+aU−t,
 A(R)=(27t²+4a³)R³+36a³R²−12a³R+a³.
Their joint law tends to the product of two uniform S3 fixed-symbol laws, with error O(p^−1/2) uniform in a. Each marginal has masses 1/3,1/2,1/6 for 0,1,3 respectively. The common geometric splitting cover of the target line is connected of degree36 and genus13. In particular the coefficients of the normalized ternary Pollock first-digit error have exact limiting law, whose Picard trace value M has mean 1, variance 5, and masses
  M=−2:4/36, −1:9/36, 1:11/36, 2:6/36, 4:2/36, 5:3/36, 7:1/36.
These are now asymptotic frequencies over targets for each prime field, not merely abstract group-element counts.

## Monodromy and genus
Work over algebraically closed k of characteristic p≥5. B is irreducible in k(t)[U], since the map U→t=U³+aU has degree three. Its discriminant −4a³−27t² has two simple roots and is not a square. Thus the geometric group is S3.

A is irreducible: as polynomial in t over k(R), the equation is
 t²=−a³(4R³+36R²−12R+1)/(27R³).
The right side has odd pole order three at R=0; it is not a square. The bivariate equation is primitive in k[R,t] (constant term in R is a³ nonzero), hence irreducible over k(t) when considered as polynomial in R as well. In the normalized cubic cR³+36R²−12R+1, c=27t²/a³+4, its discriminant is −27c(c+32). This has four simple roots, distinct in characteristic p≥5, so A too has group S3.

Any common subfield of the two splitting fields that is Galois over k(t) has group a common quotient of S3. A nontrivial quotient is C2 or S3 and includes its unique quadratic field. But the quadratic fields have different branch sets, one with two finite branch points and the other with four. They are distinct. The intersection therefore is trivial, proving geometric group S3×S3. Arithmetic group is contained in the same product via the two root actions and contains the full geometric group; hence it equals it and the splitting cover has constant field F_p.

At the two roots of c, both cubics ramify with order two inertia; at the two roots of c+32 only A ramifies with order two inertia. To see this for A, its homogenized cubic has a double root (and single distinct root) at each simple discriminant zero, also when c=0 and the single root is at infinity. No other finite ramification occurs. At infinity B has Newton slope −1/3 in t, A roots have order t^(−2/3), each giving tame order-three inertia. Inertia in the composite is cyclic because the degree36 is prime to p; it has order two at all four finite branch points and three at infinity. Riemann–Hurwitz for the degree36 cover gives
  2g−2=36[−2+4(1−1/2)+(1−1/3)]=24,
hence g=13.

## Effective counting through twists
For a class pair C in S3×S3 choose g∈C. Twist the smooth projective Galois cover by g, so its geometric Frobenius is the original Frobenius followed by g^−1. The twist remains geometrically connected of genus13. Every unramified rational target whose Frobenius belongs to C contributes exactly |Z_G(g)| rational points to this twist, the others zero, by the regular group action on the geometric fiber. There are at most 5·36 points above all branch values. Hasse–Weil on the twist yields the explicit bound
 |#{t:C(t)=C smooth}−p/|Z_G(g)|| ≤ (26√p+181)/|Z_G(g)|.
Since 1/|Z_G(g)|=|C|/36, all 9 class-pair probabilities are asymptotically the product law. The two-root-count character formula then gives the seven trace masses; its centered character is ε_B(r_A−1)+2(r_B−1), whose variance under independent uniform permutations is 1+4=5 (standard character has mean zero and mean square one). This is a uniform finite-place statistical theorem, not a conjecture about prime frequencies for a fixed target.

## Archive roots and context
The old p=3 order-36 monodromy, ratio 13/20 marked subtotal (now genus13 by Riemann–Hurwitz, not an equality of meanings), and absolute-shtuka split-place rank/trace gluing acquire a shared concrete setting. Littlewood's two-read spectral census gives the abstract 36-element law; the explicit A/B splitting cover now proves why all nine class pairs have genuine asymptotic abundance. The sharp Gilbreath local-admissibility pricing discussion similarly distinguishes residue-local allowed patterns from actual frequency; here a connected algebraic cover lets us prove the frequency rather than assume independence.
Preceding hidden-cubic proof https://github.com/eliottcassidy2000/math/commit/a4ec76493ac546aacaa2b1e50a09113f71ee7b22 .
