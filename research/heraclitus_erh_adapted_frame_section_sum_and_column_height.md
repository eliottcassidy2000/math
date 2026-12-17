# The adapted ERH frame bound: exact section budget and one cheap change of frame

**Scope.** This is a source-level quantitative refinement with a separate elementary proof, not an edited Lean proof, an ERH proof, or a global shtuka reconstruction. The [reading-edition #1046](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/f0b9d1e9daddeecc1bcbd0282d5c3d5ee4037e73) guide was checked against original pin 97456339, not used as proof evidence.

## Original dependencies

- [P.M74494.w659631](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M74494.lean#L19-L77) gives the adapted (0,1) integrated score. It calls `w096423.w598447` for a nonnegative c1 and a section recurrence with error c1*j*log(2*j), j=1,...,2D, and `w492705.w035504` for the last expansion score error c2*D²*X, where X=log(2H(D+1)). It uses the same c1 bound at every step, replacing j and its logarithm by separate worst-case bounds.
- [P.M20845.move, w299417, w390476](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M20845.lean#L26-L87) right-multiply the integral lifts by a determinant-one matrix, preserve the component filtrations/radii/degree, transport adaptedness, and identify the actual evaluated filtration. The new height H' is supplied as an input with entrywise bounds. It is not a unique consequence of the filtered object.
- [P.M62568.w629089](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M62568.lean#L20-L140) invokes that move twice: the integral shear and the primitive integer column. The original estimates use the two log bounds and the completion in [P.M54636](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M54636.lean#L13-L111).

## 1. Sharp sum-based recurrence budget

Keep the errors inside the telescoping sum, giving c1*S(D), with S(D)=Σ_{j=1}^{2D} j log(2j). The sharp universal coefficient for this numerical step is **5/2**: S(D) ≤ (5/2)D² X. At D=0 the sum is empty; D=1,H=1 gives equality. For D≥2 weighted Jensen with weights proportional to j gives
```
S(D) ≤ D(2D+1) log((8D+2)/3).
```
Write (8D+2)/3=2(D+1)(1+(D−2)/(3(D+1))). Now log(1+x)≤x, and (4D+2)/(3(D+1))<4/3<log(2(D+1)). Multiplying proves the claim (at D=2 Jensen is already strict). The inequality log 4>4/3 follows from strict midpoint Jensen for 1/t on [1,2]. Thus the base witness is c2+(5/2)c1, in place of c2+8c1. Sharpness is for summing the stated per-step envelopes, not for actual arithmetic objects attaining them.

## 2. Keep the column sums rather than the worst entry

For the shear with A=house(s), the two column sums of entry houses are 1 and 1+A. Thus H'=ceil(H(1+A)) suffices. Since H≥1 and A≥0,
```
H' ≤ H(1+A)+1 ≤ 2(H+A)^2,
log(2H'B) ≤ 2 log(2(H+A)B),    B=D+1≥1.
```
The factor 2 is asymptotically sharp for this comparison, even at the entry level: take H=s=n, and an allowed matrix with rows (n,n−1),(1,1), so the moved entry is n²+n−1. This does not assert that such data achieve a sharp integrated-score bound.

For the primitive column (a,b), one can make the other column (w,−u) with |u|+|w|≤|a|+|b|. If ab≠0, choose 0≤u<|b| with au≡1 mod b; then w=(1−au)/b and |w|≤(1+(|b|−1)|a|)/|b|≤|a|. For the coordinate axes the nonzero entry is a unit and a signed coordinate-vector completion works. So one can use the integral H'=H(|a|+|b|), preserving the very same determinant and moved filtration. In particular when D≥1,
```
log(2H'B) ≤ log(2HB M)+log 2 ≤ (3/2) log(2HB M),
M=max(|a|,|b|).
```
The comparison factor 3/2 is sharp at H=1,D=1,a=b=1 (dimension zero has no charged error). Combining both branches, the same frame predicate has witness **2 max(c2+(5/2)c1,0)**. No analytic premise, local frame compatibility, or adaptation hypothesis was removed.

Independent finite checks: all 54,864 primitive signed columns in [-150,150]^2 satisfied the determinant and column-sum conditions; for 1≤D≤40 the sum inequality was replayed as the exact integer product comparison ∏(2j)^(2j) ≤ [2(D+1)]^(5D²).
