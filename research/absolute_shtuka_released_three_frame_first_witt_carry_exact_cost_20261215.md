# The first Witt carry has an exact three-frame gluing cost

## Where this attaches to the release

The rational abc construction first puts one polynomial in three framed vanishing regions, then uses derivative-ideal elimination to produce a bounded homogeneous form. Along a separate route an auxiliary prime is chosen before the lifted point and relations, and the final prime is chosen afterward; the final vanishing applies to every integral residue lift specified in the condition. The chosen prime avoids bc. At the final point the homogeneous terminal form becomes a power of bc, so the terminal contradiction only reads the heads. **The question here is what higher data can be discarded before that final step.** The published proof uses power substitutions and weighted budgets that vary. The finite benchmark below uses an equal wall threshold p on the three actual frame moves and length two, not the published auxiliary theorem or an absolute shtuka definition. The independent reading edition calls its teaching translation provisional; source links separate it from the original verification.

## Exact benchmark

Let p be odd and let k be any field of characteristic p. Use variables x,y for the heads of two p-typical length-two Witt vectors X,Y, and a,b for their next digits. Give x,y weight 1 and a,b weight p. In each frame (X,Y), (Y,X), (X−Y,Y), require every monomial of a scalar homogeneous form to have first-slot weight at least p. A head variable contributes 1 to its own slot, and a next digit p. The restriction is in coordinates *of that frame*, not a condition on the scalar output in the old coordinates.

There is no nonzero solution in weighted degree below 2p. At weighted degree 2p+r with 0≤r<p, the dimension of simultaneous solutions is exactly

    max(0, 2r+2−p).

Thus the first actual solution has degree 2p+(p−1)/2. Dropping the carry in the shear would put a nonzero solution in degree 2p. The extra (p−1)/2 is an exact, growing gluing cost, with the same head action and the same action on the associated graded by number of next-digit factors.

### Proof

In degree 2p+r (<3p) there can be at most two next-digit factors. The X and Y walls force the two-factor component, if any, to have the shape R(x,y)ab, with R of degree r. Work in shear coordinates U=X−Y,V=Y, with heads u,v and next digits A,B. We have x=u+v, y=v, a=A+B+C_p(u,v), b=B, where

    C_p(u,v) = [u^p+v^p−(u+v)^p]/p mod p.

The B² coefficient is R(u+v,v), with u-degree at most r<p. It must be divisible by u^p, so R=0. Therefore shear on a linear next-digit piece cannot have its missing term supplied by a quadratic piece. The first two walls now give the general form

    y^p P(x,y)a + x^p Q(x,y)b + x^p y^p J(x,y)

with P,Q,J homogeneous of degree r. The B coefficient in shear must be divisible by u^p. Reducing modulo u^p and using (u+v)^p≡v^p gives v^p(P+Q)(u+v,v)≡0, which forces Q=−P by the degree bound. The A coefficient is allowed outright because A itself has first-slot weight p. The remaining condition is exactly

    v^(2p) J(u+v,v) + v^p P(u+v,v) C_p(u,v) ≡ 0 mod u^p.

Dehomogenize at v=1 (homogeneity makes the truncated condition equivalent). Put K(u)=P(u+1,1), H(u)=J(u+1,1), both of degree ≤r. The sole condition is

    H(u) ≡ −K(u) C_p(u,1) mod u^p,
    C_p(u,1) = Σ_{t=1}^{p−1} (−1)^t u^t/t.

Hence H is fixed by K, and the coefficients at degrees r+1 through p−1 impose p−1−r homogeneous linear conditions on r+1 coefficients of K. Up to row and column signs the matrix at row i=r+1,…,p−1 and column j=0,…,r is 1/(i−j). Every square submatrix is invertible by the Cauchy determinant: the row and column indices are each distinct and lie in disjoint subsets of the prime field. The rank is therefore min(p−1−r,r+1), giving the dimension. Below 2p the two first walls already force zero, since their slot weights sum to the total.

With C_p discarded, the form y^p a−x^p b at r=0 passes all three walls. At p=3 the first lift has total degree 7 and can use K(u)=1+2u and H(u)=u (modulo 3). At p=5 the first weight is 12. Neither claim relies on giving the higher Witt digit the false rule that it is just a head power. For a whole deeper Witt affine space the same calculation applies in this low degree because the third digit has weight p²≥3p.

## Reconstruction dictionary and scope

Pairwise transport is exact and invertible. Its first nonlinear carry becomes the *entire* obstruction to extending the first graded witness through the third marked frame. A marked triangle can therefore record (i) the frame changes and (ii) a filtered subspace or carry-residue map at the marked vertex. Plain arc orientations, or even the linear next-digit transition alone, do not record the cost. This test neither reconstructs the released growing-degree determinant bound nor supplies cross-prime descent. It gives a necessary benchmark for any proposed truncation or scalar compression claiming to preserve **every** such marked-frame section.

Three archive connections used to choose the calculation: [inclined socle first reads](https://github.com/eliottcassidy2000/abstract-structures/commit/d4ae1acacc4aea1858a70808295bef13f5961bf9) motivate separating the head and the missing next-digit lane; [capacity-two cut packing](https://github.com/eliottcassidy2000/abstract-structures/commit/cd74aedc2e5f1eac41139d93243bb3aaaa5f1826) suggests calculating the actual joint rank, not adding nominal wall prices; [marked reverse-Pell collision](https://github.com/eliottcassidy2000/abstract-structures/commit/0094ff1ef3f193b9f565ee9098ecd18ef185ec11) suggests retaining the lift mark even when coarse residues agree. The Collatz source separately keeps a valuation sum inside the Fourier estimate and a ternary residue in inverse routing. That is a usable design analogy for typed readouts, not a transfer of the density theorem to arithmetic geometry or a proof that every Collatz orbit descends.

## Source checkpoints
- [MIT release and verification scope](https://math.mit.edu/~drew/alpoge-anon-claude/).
- [Reading edition: identity, swap and shear](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/Auxiliary/Frames.lean), backed by original [P.M34780](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M34780.lean#L12-L37).
- [Reading edition: three-frame auxiliary vanishing](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/Auxiliary/Vanishing.lean), [elimination assembly](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Integration/Elimination.lean), [uniform selection quantifiers](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/RationalAbc/UniformTransfer.md), and [nonzero terminal value](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Integration/PrimeAvoidingBC.md).
- [Rahil Banthia's Collatz routing argument](https://github.com/anotb/collatz-density/blob/main/additive-routing/collatz-routing.tex) and [pinned newer Lean density bound](https://github.com/anotb/collatz-density-local/tree/11411b546e6fe269463730e0ff381ae435297b89).
