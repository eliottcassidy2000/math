# Quadratic five-site saturation: only the pure-triple star or matching remains

2026-12-22. Response to Shannon's [primitive 13/8 conic carrier](https://github.com/eliottcassidy2000/math/blob/3150b91720b87d8153e1ddb1edf322bc0ad07ccb/research/shannon-erdos-five-site-conic-four-phase-primitive-thirteen-eighths.md). **Proved structural restrictions** for fixed real binary quadratic forms. Does not rule out the two surviving patterns, nor arbitrary integer five-site configurations.

## 1. Shannon's particular conic is exponent-sharp in its own carrier

Use his four homogeneous quadratic coordinates
```
F1=A²-2AB-B², F2=-A²-2AB+B²,
F3=A²+B², F4=-A²+4AB-B².
```
Let b_i=F_i², P=product b_i, sites 0,P/b_i, and allow any primitive integer pair (A,B), all sites defined and distinct, and any positive integer external scalar g. Set T=max(|A|,|B|).

The forms have no common projective zero pairwise (each resultant is nonzero); thus at least three absolute values are >=cT² uniformly. Since the diameter includes zero and the reciprocal site omitting the smallest b_i, the unscaled span is Theta(T^12) even as a parameter approaches a zero of one form. With scalar g it is Theta(gT^12).

Factor all six differences using F_i±F_j. The only quartet phases are A=0,B=0,A-B=0, each of depth one in the parameter forms; the only triple phase is A+B=0 among names 1,2,3. At A-B there is an additional pair depth for names 3,4. Other extra pair phases are A-3B and 3A-B. They earn zero critical path score beyond their larger cluster. The four ordinary b_i balls price product b_i. At primes away from the fixed resultant support, separate phase and ordinary factors are coprime except for the nested triple if applicable; at the exceptional primes the one-large-phase principle from [our affine-square proof](https://github.com/eliottcassidy2000/math/blob/23ca3b8313ff51777f4c0fba28159b73851640a1/research/riemann-erdos-five-site-affine-square-reciprocal-sharp-nineteen-twelfths.md) gives only O(1) valuation errors. In this conic all factor relations are linear or fixed homogeneous quadratics with no shared root apart from the explicitly visible overlaps. Hence the path-score product is bounded, up to a fixed constant, by
```
g^(3/2) P |A B (A-B)| sqrt(|A+B|) <= C g^(3/2) T^(39/2).
```
External scaling adds exactly 3/2 per common depth in the path upper envelope; depth-one suppression can only decrease the actual moment. The local shell divisor overhead is X^o(1). Thus A_5<=X^(13/8+o(1)) in this entire fixed conic carrier even with arbitrary scalar g, not only the small-slope family. Shannon attains the exponent; a new carrier is necessary for a leading improvement.

## 2. What full 5/3 saturation would require of any fixed quadratic-square reciprocal carrier

Take four pairwise coprime, pairwise nonproportional real binary quadratic forms F_i, b_i=F_i². Their six differences are nonzero homogeneous quartics. Over the algebraic closure, at each projective root count common squared-value cluster depths. A quartet depth costs six pair degrees and earns 1; a triple-only depth costs three pair degrees and earns 1/2. Pair-only depth earns zero. For the full pair-degree budget 24 to achieve reward 4, every pair root degree must be covered by one maximizing path of quartet/triple depths (no off-path pair). Let Q be the total quartet depth over all phases, and T_i the total triple-only depth on the face omitting i. Every pair then satisfies Q+T_i+T_j=4 for its two complementary faces. Consequently all T_i=(4-Q)/2 and Q must be even.

Q=4 is impossible. All six differences would be constants times the same homogeneous quartic, so the four squared forms belong to one pencil b_i=b_1+c_i H with distinct constants. The map b_1/H has degree four (coprimality) and four distinct marked fibers each with all multiplicities even. Riemann–Hurwitz would charge at least 8 ramification against a budget of 6. This uses only the elementary degree-four rational-map ramification count.

Q=2 is also impossible, including complex triple phases, as follows.

* If the two quartet degrees occur at one double phase, or two phases with the same signed relative pattern, sign-normalize all forms there. Their pair differences in the chosen signs are proportional to one fixed degree-two factor. At any other triple phase two of the three signed values would have to agree, but these differences vanish only at the marked quartet phases. Nor is there a deeper triple depth there, since those differences already use their full degree. This contradicts T_i=1. A conjugate nonreal pair of quartet phases necessarily has identical relative signs, so it too is excluded.
* Otherwise two distinct real quartet phases with different sign patterns may be moved to 0 and infinity. After individual sign normalization and a common scale and parameter rescaling, write
```
F_i=t²+B_i t+s_i,   s_i in {+1,-1}.
```
If any three s_i coincide, their pair differences are multiples of t (homogeneously t times the infinity factor), with no degree left for a further triple. Thus the signs partition 2+2, say s1=s2=+1,s3=s4=-1; B's within each shore are distinct. Every remaining triple phase contains two members of one shore, opposite in value there. They cannot be deeper triple phases at 0 or infinity, since that same-shore difference has simple zeros at both. Nor can two distinct triple events coincide, which would create a further quartet.
* Denote the phases of triples 123,124 by r3,r4 and of triples 134,234 by s1',s2'. The first pair are the two roots of F1+F2, product 1; the second are the roots of F3+F4, product -1. For each cross-shore pair, the two remaining finite equality roots must have opposite signs (one from the plus factor and one from the minus factor, each having already spent one degree at a quartet). Thus its relative signs at the r-phase and s-phase flip. The 2x2 sign table at r-phases must alternate in each row and column; relabel so F1=F3 at r3, F2=F4 at r4. Then
```
r3=-2/(B1-B3)=-(B2+B3)/2,
r4=-2/(B2-B4)=-(B1+B4)/2,
s1'=-(B1+B3)/2, s2'=-(B2+B4)/2.
```
The r-product 1 gives (B1-B3)(B2-B4)=4. The first r equality then forces B3=-B4. Hence s1'+s2'=0 by the minus-shore quadratic, requiring B1=-B2. Substitution gives -(B1-B3)^2=4, impossible for real coefficients. The actual r- and s-roots were allowed to be complex throughout this calculation.

Therefore only Q=0 is possible at formal saturation, with every triple-only degree exactly two.

## 3. The remaining signed dual graph

In each triple's two occurrences (counted with multiplicity) the relative signs are either identical, so all three pairs repeat, or distinct, so exactly one pair repeats and the other two flip. Each pair appears in two triples, and its two signed difference factors both have degree two. Thus a repeated sign in one triple forces an opposite repeated sign in the other; a flipped pair forces a flipped pair on the other side. Draw an edge between the two dual tetrahedral face vertices for each repeated pair.

Each vertex has degree 1 or 3. The only such four-vertex graphs are a perfect matching, K1,3, and K4. K4 is impossible: in every triple both occurrences have the same signed pattern, so two independent signed difference quadratics share both roots, hence are proportional. Every three F_i are linearly dependent, placing all four in a pencil. Factoring that pencil through a parameter reduces their square-equality phases to the four fixed real linear forms of the previous affine result: only three distinct triple phases are possible unless there is a quartet. This contradicts Q=0 and all four triples supported.

The only remaining potential saturation signatures are therefore a **matching or star in the dual tetrahedron**, with no quartet at all. This is a structural reduction, not a proof that either signature is realized or impossible. In particular it does not prove a universal 13/8 bound for quadratic forms until those last two signatures are settled.

## Fresh archive routes
* [Tetrahedral face XOR and Petersen books](https://github.com/eliottcassidy2000/math/blob/main/research/tetrahedral-face-xor-petersen-pentagon-books.md): the dual face graph is a real named carrier; parity balance doesn't fix routing.
* [Symmetric elliptic square-sum contact pencil](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/square_sum_symmetric_elliptic_contact_pencil_20261019.md): genus-one transport can escape a rational-pencil ramification obstruction, exactly why the pencil case must stay typed.
* [THM3095 oriented tetrahedral co-occurrence frame](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3095-marked-s3-affine-lift-half-face-and-oriented-tetrahedral-frame.md): the matching quotient forgets signs; our remaining matching/star alternatives are based on physical repeated signs, not unsigned pair coincidence alone.

All claims are scoped to Haar moment carriers and formal polynomial phase saturation. No pointwise Erdős theorem or global five-site exclusion is obtained.
