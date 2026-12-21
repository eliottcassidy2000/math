# A characteristic nonabelian register at the third rung of the 5–11 timer pair

Use the actual mixed third group in [Heraclitus's split-deposit calculation](https://github.com/eliottcassidy2000/math/blob/f626826f3463661a3b8ac45983c3e985e818519f/research/heraclitus-parallel-5-11-timers-cross-shear-splits-then-rank-two.md), with 5-height T≥2. Its largest normal 5-subgroup P is intrinsic. It has order 5^(T+9), nilpotence class two, center of order 5^(T+3), and elementary abelian derived subgroup of rank five. Its conjugacy classes have sizes 1, 5, 5^5, respectively with multiplicities

    5^(T+3), (5^5−1)·5^(T+2), 4·5^(T+3).

In particular it distinguishes the interaction abstractly even though the scalar height does not. The corresponding normal 5-subgroup of the product of the two isolated third groups is abelian.

## Get the characteristic group before taking any further Aut

Write A=C_(5^T)×C₅, with coordinates x,y, and identify A[5] by u=(5^(T−1),0) and v=(0,1). The mixed third 5-shore is H=N⋊Aut(A) where N=A[5]^4. The normal 5-core Q of Aut(A) consists of the matrices

    (x,y) ↦ (a x+5^(T−1)b y, c x+y),
    a≡1 mod 5, b,c∈F₅.

The omitted action on the second coordinate is read mod 5. The map to the two diagonal residues is a homomorphism with quotient (F₅×)^2, and the kernel has order 5^(T+1). Its action on u,v fixes u and sends v to v+bu. Therefore P=N⋊Q is the 5-core of H. It is the 5-core of the entire third group: the complete companions J have self-centralizing products of nonabelian simple socles, and a normal 5-subgroup must centralize those socles (its intersection with them is trivial). The third 11-shore has normal 11-translation group, faithfully acted on by the unit quotient; a normal 5-subgroup would centralize the translations and thus lie in them, so is trivial.

Write L=⟨u₁,…,u₄⟩ and R=⟨v₁,…,v₄⟩ in N. Let B,C be the two elementary shears of Q (b and c generators), and let Z_a be the cyclic group of principal diagonal units a. Then Z_a, L are central in P. The only nontrivial commutators among these generating blocks are

    [B,v_i]=u_i   (i=1,…,4),   [B,C]=z,

up to sign conventions, where z is the order-five diagonal unit 1+5^(T−1) in Z_a. Indeed composing b after c adds 5^(T−1)bc to the first diagonal coefficient, while the reversed product adds zero to the second coordinate because T≥2. This also shows the pure b,c elements have order five. Thus P is a central product of a cyclic 5^(T−1) group and the 11-dimensional one-switch group, identifying one of its five central output lines. No vector with nonzero b is central (test v₁), and with b=0 the five remaining noncentral coordinates (c and R) are jointly detected by B. The center and derived orders follow.

For conjugacy, the commutator on the six-dimensional space P/Z(P) has the form

    [(b,r),(b',r')] = b r'−b' r  in F₅^5,

where r combines c with the four coordinates in R. If b≠0 this has rank five in the second argument, if b=0 and r≠0 it has rank one, otherwise zero. Each fiber in P has |Z(P)| elements, giving the stated three class counts after division by the class sizes. In the isolated 5-shore the corresponding group is a translation module over A[5]=C₅ with a cyclic unit complement. Its principal units act trivially on the translations, so its 5-core is abelian. The other isolated factors contribute no normal 5-subgroup, as above.

This is the same bracket mechanism as the two-shore tensor seam when one shore has one dimension, not the same group as the 3×7 tall seam. It isolates one switch and the five observable outputs on the actual ordinary tower. It does not establish the fourth rung or the mixed first-complete time.

## The fifth output is intrinsic and splits from the other four

Let G denote the whole mixed third rung, P=O₅(G), and D=[P,P]. Then

    D ∩ Z(G) = ⟨z⟩,     [D,G] = L,     D = (D ∩ Z(G)) × [D,G].

Indeed on L the tame first diagonal unit acts by its residue on each of the four coordinate lines. Taking residue −1 makes the commutator map on L invertible. On z all of G acts trivially, because z is scalar multiplication by 1+5^(T−1) on A and acts trivially on A[5]. Any nonzero L-coordinate fails to commute with the same tame unit. Both summands are therefore characteristic, since the formulas refer only to the intrinsic 5-core, full-group center, and commutators. In particular every actual fourth-rung automorphism preserves the one-dimensional fifth output and the four-dimensional translation output separately, rather than only preserving their sum. This is a restriction on the fourth group, not its full determination.
