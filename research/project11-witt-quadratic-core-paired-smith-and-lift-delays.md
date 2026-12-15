# Paired Smith defects for one marked Witt quadratic core

Extend [the residue-field quadratic-core formula](https://github.com/eliottcassidy2000/math/blob/9298edb17b9fbda9f90091a4b30640e6f958a35f/research/project11-quadratic-odd-subclock-shared-directions-all-ranks.md) and distinguish it from [depth-by-depth stable-kernel counts](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f67548b716b8f8b064ddce4a3d88ba06b0cf90fb/notes/project11-witt-marked-multiplication-exact-projection-and-stable-kernel.md). This note works on one chosen unramified lift with one direct summand kept throughout. It asserts no relation between primes.

Let R=W(F_q), with uniformizer p, S=W(F_(q²)), U=W(F_(q^b)) for b odd, and W=W(F_(q^(2b))). Choose θ∈S whose residue generates the quadratic field. Let B⊂W be an R-direct summand of rank r≥2. Assume its residue is not contained in a scalar F_(q^b)-line; then U B=W by Nakayama since W is quadratic over U. This assumption is automatic when r>b. Write B_m for reduction of the **same** B, as a direct summand of W_m.

**Theorem.** Put T:B→W/B, T(x)=θx mod B. Its positive finite Smith exponents occur with even multiplicity, as do its infinity exponents (missing pivots). The independent shared comparison quotient (S_m B_m∩U_m B_m)/B_m is isomorphic to im T_m; thus it has cyclic factors of lengths max(m−ν_i,0), where ν_i are the exponents. Apart from the unit channels (ν=0), finite lifting delays arrive in pairs. In particular finite packets seen at deeper precision need not give additional persistent vectors.

## Why the exponents pair

A residue class x in B_m is killed by T_m exactly when θx belongs to the same B_m. The kernel K_m is an S_m-module: multiplication by θ preserves it, because θ satisfies a quadratic equation with coefficients in R, so both θx and θ²x remain in B_m. The structure theorem over the unramified quadratic DVR says every cyclic S_m-factor of length a becomes two identical R_m-factors of length a. On the other hand, by Smith reduction over R the R_m-kernel K_m has exactly the cyclic lengths min(m,ν_i) (zero lengths omitted; infinity truncated to m). Therefore for every k≥1 the number of ν_i≥k is even. Taking differences gives even multiplicity for each positive ν, and taking k larger than all finite ν gives even infinity multiplicity.

The integral kernel is B∩θB, the largest S-direct-lattice submodule contained in B; its reduction need not equal K_m. In Smith input coordinates the image of K_(m+h) in B_m along a finite exponent ν is
```
p^min(m,max(0,m+h−ν)) R_m.
```
A unit contributes nothing to the kernel; an infinity exponent contributes a full persistent coordinate. All finite channels vanish from this projected kernel once h≥ν. Hence the all-depth stable kernel consists precisely of the reductions of the integral kernel. The finite ghosts and their delay are exact, not just ranks mod p.

## Every admissible paired profile is realizable

Suppose we prescribe z unit exponents, k positive finite pairs, and l infinite pairs, so r=z+2k+2l. The exact ambient requirement is b≥z+2k+l. Necessity: over the fraction field, S B has dimension r+rank(T) over Frac(R), hence dimension (r+rank(T))/2=z+2k+l over Frac(S). For construction, take disjoint S-coordinate axes:
- A unit channel is the single R-vector e on one S-axis; θe is primitive outside B.
- A pair of equal finite exponent ν>0 uses independent S-axes e,f and the two R-vectors e and θe+p^ν f. Modulo their span, θ sends these vectors to −p^ν f and p^ν(θ f−a f), where θ²=aθ+c. The two latter coordinate directions are independent with unit determinant. Therefore precisely two cyclic pivots have exponent ν. The vectors spanning B remain primitive since their residues are the independent pair e,θe.
- An infinite pair is the entire S-line Se, forever stable.

If there is any positive or infinite pair, the two residues e,θe cannot belong to a common scalar odd-subfield line, so the initial assumption is automatic. If all channels are units and r≥2, choose the first two S-independent axes to reduce to 1 and a point outside both residue subfields, then complete the S-frame. This ensures the same assumption. Thus the local parity law is sharp for every profile, including arbitrary independent delays.

The [finite Smith replay](https://github.com/eliottcassidy2000/math/blob/2611162cb965611100e49a9ec1547bb2d6c44465/04-computation/project11-witt-quadratic-core-paired-smith-replay.js) checks 6,000 direct summands modulo 32 and explicit paired profiles, finding 28 distinct profiles in the sampled ambient ranks. For example exponents (1,1,3,3,∞,∞) give six apparent kernel directions at depth one; only the last two are reductions of a coherent integral direction. The insight for a proposed absolute comparison is to preserve the exponent-paired lift profile rather than extrapolate coherent sections from equal finite fiber sizes.
