# A one-priority recursive test for splitting any number of finite flags

The [three-flag lex restriction test](https://github.com/eliottcassidy2000/math/blob/270ae404ec1b9263f6a76782ab3d6463785c02ab/research/absolute-shtuka-lexicographic-restriction-triple-splitting.md) extends to any finite family over a field. Pick any one flag B as priority. On G_b=B_b/B_(b+1), let π_b be the projection and write A_i^b(a)=π_b(B_b∩A_i(a)) for the images of all the other flags.

A simultaneous adapted basis exists **if and only if** both tests hold:
1. For each b the induced flags A_i^b simultaneously split on G_b.
2. For every tuple of remaining indices a, the following inclusion is an equality:
```
π_b(B_b ∩ all A_i(a_i)) = intersection_i A_i^b(a_i).
```
Thus one priority order suffices recursively; the test never changes the priority order within a layer. It is constructively affirmative: choose the recursively certified graded bases, and lift them using the named equalities.

**Proof.** Necessity follows by taking coordinates of a simultaneous basis and discarding the pieces below B_(b+1). Conversely for each basis vector of G_b choose its deepest membership in each induced flag; it belongs to the intersection of those named steps, so the equality supplies a lift that belongs to every one of the corresponding original steps. The lifts of all the graded bases form a basis of V by successively projecting onto the graded pieces of B. For each step of each A_i, the lifts belonging to that step are an independent set of size Σ_b dim π_b(B_b∩A_i(a_i))=dim A_i(a_i), so they span it. This proves the criterion and the algorithm. Applying it recursively terminates at a single flag, which always splits over a field.

**Reduce comparison cost after the graded splits are known.** For a fixed adapted graded basis, mark every *occupied* membership tuple: the label of a nonzero basis block consisting of vectors with that exact tuple of deepest levels. It suffices to check the inclusion above only there. Indeed each vector to lift needs only its own tuple, and the proof of sufficiency never invokes an unoccupied one. The set of occupied tuples is intrinsic once a common graded split exists, since its cardinalities are the Möbius atoms of the graded intersection table. At most dim G_b such tuples occur at depth b and therefore at most dim V across that priority flag, instead of the entire product of flag lengths. The analogous count applies separately at each recursive stage; no claim is made that finding all induced adapted bases requires only pair reads.

For three flags the induced layer always splits into two flags, and condition 2 is exactly the earlier lex restriction test. For four or more, paying for the equality alone cannot omit test 1: take B to be the trivial one-step flag, for which all the equalities are automatic, and let the other flags be a nonsplit binary circuit. This distinguishes ordinary intersection data from lifting the *named* graded witnesses. Nothing here guarantees a compatible integral or Frobenius lift.
