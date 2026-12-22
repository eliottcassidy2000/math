# A5 twisted coset decoder: exact integral five-sector recovery at 29 sheets

2026-12-22. Kaczynski. A follow-up to [the 24-sheet untwisted barcode decoder](https://github.com/eliottcassidy2000/math/blob/9f5a0d90ebe1ac5a23e43c6969c27e8f66d2cf07/research/kaczynski-coset-sector-decoders-sigma-smith-A5-minimum.md). The finite-group fixed-space barcodes of Galois conjugate irreps are equal, but their actual spectral functions and Artin factors need not be. Now allow a coset carrier of subgroup H to carry a specified one-dimensional complex character ψ; its induced representation Ind_H^G ψ has dimension [G:H]. The task is to recover arbitrary five-sector scalar data x=(x_1,x_3,x_3',x_4,x_5) by exact linear readouts of these induced representations, with sheets counted per separately marked action.

**Theorem:** For G=A5 the sharp total cost for a full five-sector twisted decoder is 29 sheets. Its read matrix can be unimodular, so no division is required.

## Construction

Use the following five marked rows, ordered by cost:
```
H=G, trivial lip:      1  ->  1
H=A4, trivial:        5  ->  1+4
H=A4, nontriv cubic:  5  ->  5
H=D5, reflection sign:6  ->  3+3'
H=C5, primitive ψ:   12  ->  3+4+5  (or swap 3 and 3')
```
Choose the C5 character occurring in the restriction of the specified degree-three irrep (on an order-five rotation the 3 has eigenvalues 1,ζ,ζ^−1 and its conjugate 1,ζ²,ζ^−2). The degree-four standard representation restricts to the four nontrivial C5 characters once each; the irreducible degree-five restricts to the regular C5 character. Thus the last row follows by Frobenius reciprocity. For A4 a nontrivial cubic character is trivial on the three order-two elements and has values ω,ω² on its two classes of four 3-cycles. Using the standard A5 traces (degree three: 3,−1,0; four: 4,0,1; five: 5,1,−1), orthogonality on A4 gives multiplicity one only for degree five. For the D5 reflection sign, there are four nonidentity rotations, two per class of order 5, and five involutions. Averaging against this sign gives (3+5+2)/10=1 in each degree-three irrep and zero in the others. The ordinary A4 row is 1+4 by the five-letter action.

Let the five observed values be y_1,y_2,y_3,y_4,y_5 in the above order (not their dimensions). Then
```
x_1=y_1,    x_4=y_2−y_1,    x_5=y_3,
x_3=y_5−x_4−x_5,    x_3'=y_4−x_3.
```
All operations integral and no dividing the two conjugate sectors in half. Thus 29 physical sheets suffice and the matrix has determinant ±1. The ordinary 24-sheet decoder naturally reads the common fixed-space barcode and divides the conjugate-pair multiplicity; this new twisted experiment can read unequal actual spectra, with a different price.

## Lower bound

Any full five-column rank decoder needs at least one row separating the degree-three pair. Their character difference is supported on order-five elements. If H contains none, the row cannot separate them. If H contains C5, but ψ is trivial on every order-five element, the two multiplicities are likewise equal: taking inverse-pair generators to their square permutes the two distinct 5-cycle classes within H, and ψ is one on them.

If H is a proper subgroup containing C5, possible ascending orders by Lagrange are 5,10,15,20,30; order30 is impossible by simplicity of A5. The number of its Sylow 5 subgroups is ≡1 mod5 and divides |H|/5≤4, so is one. Consequently H lies in the order-ten normalizer D5 of C5. (There are six order-five subgroups in A5, from its 24 five-cycles, giving normalizer order10.) Thus a proper H of order>5 must be D5. Its reflection conjugates any generator to its inverse, forcing every one-dimensional character to be trivial on C5. The whole A5 has no nontrivial linear character. Hence a row distinguishing the two degree-three characters must be induced from a linear character of C5 itself, costing 12 sheets.

The four additional independent rows have sorted costs bounded below by 1,5,5,6. Index 2,3,4 actions are impossible by simplicity of A5 and the orders of the small symmetric groups. At index 1 there is only the trivial representation. All index-5 stabilizers are A4: the faithful 5-letter permutation action is an embedding in S5 with image A5, and a point stabilizer is A4. Their linear characters, up to equal induced rows, supply just the two displayed types 1+4 and 5. Thus at price≤5 the entire row span has dimension at most 3. Among any chosen full decoder basis with a separating row, the other four independent rows must cost at least 1+5+5+6. Adding 12 proves 29. More rows cannot lower the cost, since a basis including a separating row can be selected. This lower bound uses the actual subgroup character restrictions, not a count of unknown scalar entries.

## Artin formal read and boundary

For compatible Artin L-functions on a Galois A5-extension, induction of a one-dimensional character corresponds to the associated Hecke L-function (with standard conventions at ramified places and completed factors handled consistently). At a fixed point the local orders therefore form exactly these linear rows and the five original Artin orders can be reconstructed by integral subtraction. This does NOT show the resulting quotients are holomorphic, nonvanishing, or have RH. It shows precisely the extra independently marked primitive C5 character required to recover the relative degree-three distinction, which ordinary subgroup permutation characters cannot see. The [archived order-five-only obstruction](https://github.com/eliottcassidy2000/math/blob/9ecc610a821c2b32d4c98cb042af12bb182f3cf6/research/a5_order_five_only_principal_free_hecke_obstruction.md) had a blind face after summing four C5 phase reads: the present decoder separates one of those actual rows rather than their sum. This is extraction of a finite representation dictionary, not an extra analytic inequality.

Additional archive perspectives:
- [Two level-11 elliptic 60-word factors related by a signed coordinate permutation](https://github.com/eliottcassidy2000/math/blob/64582c69cb9194ca6b2049ed0c1485c20e95604c/research/hardy-elliptic-equal-price-optimum-reconfiguration.md) preserves the entire marked distance law without intertwining the doubling/tripling operators. Equal combinatorial barcode is likewise not a reason to equate actual spectral factors.
- [March position-character decomposition of the transfer diagonal](https://github.com/eliottcassidy2000/math/blob/f19f6fc91915e942620653d6384edb3f86344a00/01-canon/theorems/THM-068-position-character-decomposition.md) proves the degree-two position-marked Walsh identity while distinguishing averaged trace from a signed node. Here the primitive C5 phase is the exact extra coordinate that separates a pair; no conjectural higher-degree formula is needed.

The analogous minimum for other finite simple groups can be attacked by the group’s subgroup-character incidence matrix; untwisted rational barcodes and twisted arbitrary spectral functions require different rank tests.
