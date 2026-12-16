# Four nonunit tap marks: an exact two-channel obstruction in the dyadic band

The [nonunit pair-band size bound](https://github.com/eliottcassidy2000/math/blob/cc72bea5877911ccf2995f05a79c7398333a6b1d/research/rh-witt-pair-band-nonunit-marks-and-crt-sharp-footprint.md) detects which marks contribute to asymptotic cut width. The [seven-unit Fano obstruction](https://github.com/eliottcassidy2000/math/blob/675654227885489bc806ceb3e87009fe51fbd695/research/rh-witt-fano-pair-channel-characteristic-two-intrinsic.md) instead detects an exact small width. Here two independent Plücker relations force a new exact width even for nonunit marks, so reducing all singleton coefficients modulo p would lose the point.

## The obstruction

Let R=Z/p^k and suppose a four-tap matrix K=A B factors through R², has K_ii=c_i, and K_ij K_ji=0 for all distinct i,j. Put v_i=v_p(c_i), and suppose all six v_i+v_j<k. Put δ=min_(i<j)(k−v_i−v_j)>0. A **necessary** condition for this factorization is that x²+x+1 have a root in (Z/p^δ)^×.

Choose integer representatives for A and B and write α_ij for the determinant of the corresponding two rows of A and β_ij for the determinant of the corresponding two columns of B. The principal 2-minor is
  α_ij β_ij = c_i c_j mod p^k.
Consequently in the integer lifts the two valuations sum to v_i+v_j; dividing both sides by p^(v_i+v_j) gives unit congruences mod p^δ.

Put X=α_12 α_34, Y=α_13 α_24, Z=α_14 α_23, and X',Y',Z' for the β products. The exact integral Plücker relations are X−Y+Z=0 and X'−Y'+Z'=0. Corresponding paired valuations sum to V=v_1+v_2+v_3+v_4. The minimum valuation of X,Y,Z is attained at least twice; the same fact for the primed relation says the maximum valuation of X,Y,Z is attained at least twice. So all three valuations are equal. Divide the two relations by their respective common powers. The resulting six numbers are units; write x₀,y₀,z₀ for the first triple. Mod p^δ the primed triple is a common unit times (1/x₀,1/y₀,1/z₀), by the six 2-minor identities. Thus y₀=x₀+z₀ and 1/y₀=1/x₀+1/z₀, implying y₀²=x₀z₀. The ratio x=x₀/z₀ satisfies x²+x+1=0.

## Exact consequences

* If p≡2 mod3, the necessary root does not exist even modulo p (including p=2). Therefore any four taps with nonzero pair products require at least three channels. In particular if 4≤N≤6 and every dyadic mark has nonzero square, the exact central channel width is **three**: the integral rank-three Pascal factorization in the [pair-band construction](https://github.com/eliottcassidy2000/math/blob/9b5bfc58b6e823bcb3542d27bdd5742c68051676/research/rh-witt-sharp-layered-carrier-for-pair-visible-band.md) supplies up to six, after scaling columns by these marks. This conclusion also holds for p≡2 mod3 other than 2.
* For p=3, no root lifts modulo 9 (any root mod 3 is 1, and x=1+3u gives x²+x+1≡3 mod9). Thus three channels are exact for 4≤N≤6 when every pair product survives with at least two digits remaining.
* For example, four equal marks 2 modulo 8 require three channels despite all four singleton marks reducing to zero modulo 2. Modulo 4 they require only one, since all pair products vanish. With four equal marks 3 modulo 81, the exact width is three by the two-digit ternary obstruction.
* When the proposed root does exist this argument alone gives no realization or lower bound of three. Over a field with all c_i nonzero, four still cannot fit in two channels: any triple requires a directed 3-cycle in the off-diagonal support to cancel its nonzero diagonal product, since the 3-minor must vanish in rank two. A pair can supply at most one oriented arc. On four vertices every pair then has a fixed orientation, which is a tournament and cannot have all four triples cyclic. This latter proof does not apply directly to nonunits.

This is a genuine four-mark projective compatibility test: the two matrices of minors cannot be treated as unrelated residues. It parallels the [offset quartet's loss of a projective symmetry at the next digit](https://github.com/eliottcassidy2000/math/blob/b71fec57b26824258d6f70db07ec119b3b9eb2d3/research/beal-offset-quartet-harmonic-lifts-and-aliquot-clocks.md), but the obstruction here is the equianharmonic equation, not the harmonic one. The scope is finite central channel width, with pair-only interactions; nothing here estimates primes.
