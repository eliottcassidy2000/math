# Exact Arf-sign reading costs under subfield restriction

The [base-field marked theta calculation](https://github.com/eliottcassidy2000/math/commit/15ab9a5c19a3e7a8702e352e29dd344057d8cb24) assumes that one read returns a scalar in the entire descended field F_q. Here the hardware reads one scalar in an intermediate F_{2^a}, where q=2^f and a divides f. This distinguishes information in the marked trace from mere count of available field coordinates.

Take the same marked family, with remaining polar rank 2u over F_q and active-radical flag δ. Allow a read of the form Tr_{q/2^a}(Q(v)−Q₀(v)), with v selectable in the descended space; Q₀ is the fixed baseline refinement. Let d=f/a. If the sign is nonconstant, the exact worst-case costs in these smaller-field scalars are:
```
 adaptive = ud+1,
 fixed    = 2ud+δ.
```
When u=δ=0 neither needs any read. In particular an active radical costs just **one** smaller-field scalar, not d, even though each paired symplectic direction costs d. With one symplectic pair over F₄ and one active radical, the cost is 3 adaptive or 5 fixed single-bit reads, versus 2 adaptive or 3 fixed whole-field reads.

## Proof

As in the base-field calculation, write Q_z(v)−Q₀(v)=B(z,v)^2. Relative trace commutes with squaring, so a result can be unsquared in F_{2^a} to give an ordinary relative-trace pairing. By nondegeneracy of the relative trace pairing and of the original ambient symplectic form, every F_{2^a}-linear functional of the allowed parameter z is of this form, and every allowed read is one such functional.

Now view the trace sign Q(z) on the smaller-field vector space using the smaller-field quadratic form Tr_{q/2^a} Q(z), followed by its absolute trace. Its polar pairing is Tr_{q/2^a} B, of rank exactly 2ud: a z outside the old radical has a surjective F_q-linear pairing with the parameter space, so its traced pairing cannot vanish identically. On the radical, a nonzero original squared-linear functional is onto F_q; it remains nonzero after relative trace. Any squared-linear form over the smaller field is the square of one linear functional. Thus its radical flag is still δ, with no multiplier d. Apply the symplectic normal form and affine-leaf counting from the base-field proof over F_{2^a}. A final scalar query is chosen after the ud first coordinates are read; a fixed bank has to retain both coordinates of every pair and the one active radical direction if present.

This is a query-model theorem, not a reconstruction of the whole refinement or a descent existence statement. Its array analogue is the [Gilbreath marked selector](https://github.com/eliottcassidy2000/math/blob/921e074993d7806e27ef64d5d336aabd8eb06001/research/gilbreath-pascal-two-views-strip-all-ragged-defects.md): the useful compressed observation is a named linear read, not a uniform quotient of each coordinate.
