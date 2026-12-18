# Thickened Witt diagonal with fixed source slot weights

The [three-sector all-total-weight count](https://github.com/eliottcassidy2000/math/blob/7d349d1f93ef26fdbb0e7cc2c4f9ba46b64cd522/research/littlewood-witt-three-sector-thickened-diagonal-count.md) showed that the first carry can be discarded for the **total** Hilbert series in a low-threshold window. This does not survive fixing source slot weights. The carry instead turns a single monomial test into a Vandermonde rank, giving an exact fixed-weight count.

Use the same three source ideals, after negating the second Witt slot:

    I=(x^a,X),  J=(y^b,Y),  L=((x−y)^c,X−Y+C(x,y)),
    C=(x^p−y^p−(x−y)^p)/p  reduced mod p.

Here p is odd, the heads x,y have weight 1 and the first tails X,Y weight p. For the actual depth-three e=2 valuation calibration this covers raw cutoffs 0<G_i≤p, with a,b,c their respective half-cutoffs rounded up, by the cited all-total-weight count. More generally the algebra below applies to these ideals at arbitrary a,b≥1 and 1≤c≤p. The second-tail coordinates at e=2 are independent spectators of weight p²; fix their monomial before applying the formula and sum over those choices. Primary input: [original Lean sector maps](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37) and [depth-three valuation basis](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md). No Lean files were rebuilt.

## Exact rank

Fix active weights A,B after removing the spectator monomial. For each k≥0 form the list

    S_k = {i≥0 : j=k−i≥0, pi≤A, pj≤B,
                  i>0 or A≥a, and j>0 or B≥b}.

The simultaneous dimension in this bidegree is

    sum_k (|S_k| − min(c, |S_k mod p|)).

For the linearly replaced third sector (C=0), replace the subtracted term by 1 for each nonempty list. When c=1 this recovers the monomial-image rule in the [first-positive-cut slot count](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6b08b426678d39107ab5db8aa029d169dd1f4216/sources/hardy-witt-three-sector-small-positive-cut-with-slot-bounds.md).

## Proof

Since I∩J=IJ, its fixed-(A,B) monomials are indexed by (i,j) as above, with head exponents A−pi and B−pj. To test the third ideal, reduce modulo d^c for d=x−y and put X=Y−C. Invert y in this quotient: this loses no information, since K[y,d,Y]/(d^c) is free over K[y]. At fixed total weight divide by y^(A+B), and write ε=d/y and T=Y/y^p. The normalized image of a monomial becomes

    (1+ε)^(A−pi) (T−ψ(ε))^i T^j,     ψ(ε)=C(1+ε,1).

The truncation c≤p makes (1+ε)^p=1, so the first factor is the same unit (1+ε)^A for every column. The coefficient of ε in ψ is 1, hence s=ψ(ε) is an invertible change of nilpotent parameter. After dividing out the common unit the columns are (T−s)^i T^j in K[T,s]/(s^c). Different k=i+j have disjoint ordinary homogeneous degrees in this last ring just for this calculation; they cannot cancel. Within one k the column coefficients are the truncated binomial vector of i up to signs, padded by zeros for powers above k. They depend only on i mod p. For m distinct residues, the first min(c,m) binomial rows are evaluations of polynomials of degrees 0 through min(c,m)−1 with invertible factorial leading coefficients. Vandermonde gives rank min(c,m). There are at least min(c,m) available rows because m≤k+1. This proves the formula.

## Quinary witness

At p=5, e=2, original source bidegree (25,25), neither spectator can appear in IJ because then its own active weight is zero. The two coordinate sectors give 36 dimensions for each of the cutoffs below. The actual third sector leaves:

| Common raw cutoff | Thickness c | Actual dimension | Linear replacement |
|---:|---:|---:|---:|
| 1 or 2 | 1 | 25 | 25 |
| 3 or 4 | 2 | 16 | 25 |
| 5 | 3 | 9 | 25 |

Here S_k contains all i between max(0,k−5) and min(5,k), inclusive. The ranks are 11,20,27, from the eleven list sizes 1,2,3,4,5,6,5,4,3,2,1. At k=5 the zero and five addresses coincide mod 5. These are also the dimensions at total degree 50 with **both upper caps 25**, since that corner forces fixed bidegree. Therefore even actual rectangular upper caps can detect the carry despite equality of every uncapped total-weight count. General rectangular interiors require combining images of several bidegrees before taking rank; this proof does not assert that their fixed-bidegree dimensions add.
