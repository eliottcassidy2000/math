# Named versus freely completed mixed Witt carries

18 December 2026. The [single-coordinate carry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/585e57c6be2006213c30032574eabcb60a2293ea/sources/heraclitus-witt-higher-precision-exact-tensor-carry.md) and [mixtures of pure next-digit directions](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1a2254866ebdd92d505cf3968cf2bb2fbd1b241e/sources/hardy-witt-mixed-direction-carry-perfect-imperfect-ranks.md) treat ordinary degree m=p^r. Here the mark itself is a mixed monomial. Preserving its entire new-coordinate table is different from keeping one scalar and filling in the other entries optimally.

Let H=K[y_1,...,y_d]/(y_i^q), char K=p, q=p^(r+1), J its positive-degree ideal, and m=p^r. The old coefficient box has every exponent <m. Let B_f(a,b)=f(ab) and let C_f be its restriction to J×J. This is the two-leg reduced product coproduct. The original Lean [w073250 and D](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M36453.lean#L69-L78) realize it by collecting the probe coefficient in a product of universal addition substitutions. The reading edition's [power identity](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/c3a8a4741ea9b063875c8935547df19f3f39c0c7/RATIONAL_ABC.md#the-p-th-power-of-a-witt-derivative-is-the-next-level) concerns composition instead.

## The complete new table is fixed

For alpha in the new box but not the old one, take f=D_alpha+g with g supported in the old box. Then the minimum rank of C_f is product_i(alpha_i+1)-2. Index each leg by proper nonzero divisors of y^alpha, using rows beta and columns alpha-gamma. Lexicographically order beta and gamma with a coordinate having alpha_i>=m first. If beta>gamma then alpha+beta-gamma is lexicographically greater than alpha: its coefficient is zero because it is outside the new box or above all the old exponents. The matrix is triangular with unit diagonal. At g=0 exactly those complementary products are nonzero, proving equality.

## Only the named scalar is fixed

Allow any f satisfying f(y^alpha)=1. Put s=sum alpha_i>0. The exact minimum is s-1 if s<q, and it is at least s if s>=q.

Indeed A=H/Ann(f), where Ann(f)={a:f(aH)=0}, is a local quotient of dimension rank B_f. Always rank B_f=rank C_f+2 in this situation. Choose a highest-degree monomial b with f(b) nonzero. The block on (1,b) is nonsingular since B_f(b,J)=0. Eliminate the pairings of 1 with the other positive-degree vectors by adding multiples of b; their internal pairings do not change. Now y^alpha survives, so the maximal ideal of A has nonzero s-th power. Its successive powers strictly decrease until zero, giving dim A>=s+1. Equality forces a principal maximal ideal and A=K[t]/(t^(s+1)). But every element of J has q-th power zero by Frobenius. Thus equality is impossible if s>=q. For s<q, send every y_i to t and pull back top coefficient from K[t]/(t^(s+1)). This quotient has dimension s+1, and the named scalar is 1.

In the binary 2→4 box, x²y thus costs four channels with its new table pinned, but only two when the other entries may vary. The one-line construction is valid over every field, not just perfect fields, because only one scalar is prescribed.

## First saturated mixed degree: exact table in characteristic two

For two probe coordinates and q=4 the free-minimum table, rows and columns indexed by their exponents, is:

    —  0  1   2
    0  1  2   6
    1  2  7  10
    2  6 10  14

For support in degree at least five, swap x,y if necessary so that the lexicographically maximal supported term is (3,2) or (3,3). The proper-divisor argument above applies to *any* lexicographically maximal term regardless of how the lower terms are supported. It gives rank at least 10 or 14, attained for the corresponding bare marks.

For degree four we can consequently assume f has no higher terms. Choose maximal nonsingular minors in each complementary degree block (i,4-i). Their union is block anti-triangular because higher degree sums vanish. The two end blocks supply one rank each. The blocks (1,3) and (3,1) supply two each: for the homogeneous degree-four part of f, rank less than two there would make its graded quotient have at most one degree-one generator, whose fourth power is zero, contradicting survival of degree four. Finally, if the mark is x³y, the degree-two block on x²,xy has entries (0,1;1,f(x²y²)), hence rank two; xy³ is symmetric. If the mark is x²y², the degree-two block in the basis (x²,xy,y²) is

    [0 a 1]
    [a 1 b]
    [1 b 0]

where a=f(x³y), b=f(xy³). Its determinant is 1 in characteristic two. Subtracting the two constant legs gives lower bounds 6 and 7 respectively, both attained by bare coefficients. Thus even changing every other new entry cannot reduce the seven channels at x²y².

The result complements the [simultaneous Frobenius bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/57f56dcdf7a0073176e69a52ab78fdd02d9e6bee/sources/riemann-witt-simultaneous-frobenius-diagonal.md) and [linear-choice obstruction](https://github.com/eliottcassidy2000/math/blob/4de502e8daa2ad6dcf9cdba0e9bd8239ff6abc12/research/ramanujan-witt-simultaneous-carry-curvilinear-minimum.md). It names an actual mixed monomial, not a linear combination of pure new directions. The [positive Pascal carry cones](https://github.com/eliottcassidy2000/math/blob/688ae9b19774450a91d7990daf4bacfcd92139c7/research/gilbreath-positive-pascal-carry-cones.md) distinguish the transported mark from where it is read; the [composite Witt returns](https://github.com/eliottcassidy2000/math/blob/c7307f5ec9a910ed8c786d6995fc3a70d8eb9814/research/witt-composite-returns-exact-named-ghost-ambiguity.md) distinguish separate scalar completions from a coherent bank. Neither the theorem nor its finite replay asserts that the named mark occurs in the arithmetic certificate subspace.

[Exact finite replay](https://github.com/eliottcassidy2000/math/blob/080bb20bdaa77b857bf8d8b05de7ff3f08001eb4/research/witt-mixed-monomial-carry-f2-replay.js): all 65,535 nonzero functionals over F₂ on the two-coordinate exponent-4 box. [Hadamard's independently derived corner theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/743a31eac5c5da608d2b3c8eaf65acc062c513f3/sources/witt-binary-two-coordinate-diagonal-sharp-all-quotients.md) extends the saturated (2,2) corner to (q−2,q−2) at every binary precision; the small table here also separates the asymmetric degree-four marks from that corner and contrasts them with the free rank below saturation.
