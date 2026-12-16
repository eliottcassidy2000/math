# Higher-genus adaptive pencils: exact one-digit price and a depth lower bound

This closes the one-digit constant left open in [higher-genus pencil jets](https://github.com/eliottcassidy2000/absolute-shtuka/blob/78020b7b9ad92fdf84592b88f086c8d7d07f1d46/sources/project04-higher-genus-pencil-jets-fixed-versus-adaptive.md). Keep that local direction model over a complete DVR with residue field of size q, known off-canonical reduction, no reporting errors, and q>2g−1. Let m=g−1 be the number of affine projective coordinates in a valid normalized chart and L the number of remaining digits. Set Q=q² and H=Q−1+(m−2)(q−1).

**Result.** One digit takes exactly H adaptive pencils in the worst case. For L≥1 the unrestricted adaptive cost A_L satisfies
```
L(Q−1)+(m−2)(q−1) ≤ A_L ≤ L[Q−1+(m−2)(q−1)].
```
The lower bound allows probes to report arbitrary higher valuation; it does not assume a digit-by-digit protocol. In particular for fixed genus and L this is asymptotic to Lq². At genus three both ends are already equal. No matching higher-genus formula at all depths is claimed.

## Turn an adaptive branch into a multiscale punctured cover

Write the unknown normalized direction as its known reduction plus m free coordinates over R/(π^L) for the remaining digits. At each query follow an adversary which returns the **minimum report still possible** among compatible directions; this always leaves a nonempty set. Because no compatible direction had a smaller value, the only eliminated directions are those in a simultaneous congruence flat, where both pencil evaluations vanish to one order beyond the report. Ignore queries that eliminate nothing. At a leaf identifying direction x, all these flats avoid x and together cover every other direction.

A depth-k flat is defined by two affine equations modulo π^k on the new digits, whose two linear forms are independent modulo π. Indeed a nontrivial probe must reduce to a two-plane inside the known direction's kernel, so its two rows are independent in the normalized affine coordinates. When k≥2, both equations are satisfied by x through k−1 new digits but not k. This argument uses only independent lifting, not a vector-space identification of the whole DVR over its residue field.

With one digit, the eliminating flats are ordinary affine codimension-two subspaces covering all of F_q^m except x and avoiding x. [Jamison's punctured affine covering theorem](https://www.sciencedirect.com/science/article/pii/0097316577900012) gives H as a lower bound even when all codimension-two directions are permitted. The [anchored-pencil upper construction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/78020b7b9ad92fdf84592b88f086c8d7d07f1d46/sources/project04-higher-genus-pencil-jets-fixed-versus-adaptive.md#feedback) uses q²−1 tests to locate the first two coordinates followed by q−1 for each remaining anchored coordinate. All these pencils are geometrically valid by the q>2g−1 hypothesis. This proves exactness in the actual restricted read model.

## Charge a probe to every scale it can eliminate

Let c_k count the eliminating flats of depth k along the minimal-report branch. For each j consider the stratum of all directions first differing from x at digit j, with uniform counting measure total one. Put a=q^(m−2), so there are aQ−1 nonzero next-digit choices in this stratum. A depth-k flat hits none if k<j; if k=j it hits exactly a next digits, because its projected affine flat avoids x's digit. If k>j its projection contains x's digit and hits exactly a−1 other next digits. In the latter case each future tested digit eliminates all but a fraction 1/Q of lifts by independence, giving fraction Q^(−(k−j)) through depth k. Covering the whole stratum gives the simultaneous inequalities
```
a c_j + (a−1) Σ_(k>j) Q^(−(k−j)) c_k ≥ aQ−1.
```
The deepest sibling family yields more than counting: only depth-L flats can hit it, and those form a punctured affine cover. Thus c_L≥H by Jamison.

Set b_j=c_j−(Q−1), P=Σ max(b_j,0), D=Σ max(−b_j,0). The geometric sum gives
```
a b_j + (a−1) Σ_(k>j) Q^(−(k−j)) b_k ≥ (a−1)Q^(−(L−j)).
```
If all b_j≥0 then Σb_j≥b_L≥(m−2)(q−1). Otherwise sum the inequalities over b_j<0, discarding negative contributions from later depths. Each positive b_k is charged by at most Σ_(t≥1)Q^(−t)=1/(Q−1). For a>1 this gives D≤[(a−1)/a]P/(Q−1)<P/(Q−1) and hence P−D>(Q−2)D≥Q−2. Under q>2g−1 the required excess (m−2)(q−1) is smaller than Q−2. If a=1 negative b_j are directly impossible. Thus the total number of eliminating queries is at least the stated lower bound; noneliminating queries can only add cost. The upper bound is the anchored digit algorithm in the preceding source.

This is a sharp one-digit and depth-linear multiscale result for local geometric direction probes. It is not a bound for arithmetic heights, reconstruction of a global curve, or an absolute shtuka.

[Pinned Project 04 geometric note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d5c49988fabbe9d1bb52f8da11ab85e518518a8a/sources/project04-pencil-jets-jamison-exact-one-digit-and-depth-lower.md).
