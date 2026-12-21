# A perfect saturated quotient splits even with arbitrarily many central layers

[Riemann's saturation lemma](https://github.com/eliottcassidy2000/math/blob/82b2f09d014745334feb8a9b403bdb2595933397/research/riemann-tower-fixed-terminal-hypercentral-quotient-saturation.md) gives a fixed centerless quotient on the tail of an ordinary reverse Aut ray into one finite terminal. It splits the successor when the input hypercenter is its center. If the saturated quotient is perfect, **the input can have any hypercentral length**: the successor still splits, and a quotient on an infinite such tail is automatically complete.

Let U=Z∞(G) be the hypercenter of a finite G, let S=G/U be perfect, and let L=γ∞(G) be the stable lower central subgroup. Then
```
G=LU,     [L,U]=1,     L=[L,L],     L/Z(L) ≅ S.
```
Proof: the lower central series surjects onto S at every step, giving G=LU. For the commuting assertion use induction on upper-central depth. Suppose L commutes with Z_(j−1)(G), and z∈Z_j(G). The map f(l)=[l,z] takes values in Z_(j−1), which commutes with L, so f is a homomorphism. It is G-equivariant because conjugating z changes it by an element of Z_(j−1), which commutes with L. As [L,G]=L, this gives [f(L),G]=f(L). A subgroup of a finite upper-central term cannot equal its own commutator with G unless it is trivial: repeated commutators lower the upper-central index. Thus [L,z]=1, proving the assertion. The stable lower central subgroup of the central product LU is the image of the stable lower central subgroup of L×U; the nilpotent factor U contributes nothing, so L is itself perfect. Finally Z(L)=L∩U because L commutes with U and S is centerless.

Now put A=Aut(G) and I=Inn(G). The image of L in I is exactly γ∞(I) and is isomorphic to S (its kernel is Z(L)). This image is characteristic in I, hence normal in A. It is centerless, so it intersects Z∞(A) trivially and commutes with it. If |A/Z∞(A)|=|S|, the image of L fills the quotient and
```
A ≅ S × Z∞(A).
```
This conclusion did not use completeness of S or assume U=Z(G).

On a saturated infinite reverse ray with perfect quotient, every rung is the successor of another saturated rung and hence is S×N with N finite nilpotent. The two factors are characteristic: S is the stable lower central subgroup and N its centralizer. Therefore Aut(S×N)=Aut(S)×Aut(N). Since S is centerless, Aut(S) is centerless too, and |Aut(S)|≥|S|. Saturation forces equality and also forces Aut(N) to be nilpotent. In particular S is complete, and the tower really runs in the nilpotent factor. This prohibits directly indecomposable rungs on such a tail. It does **not** classify the nilpotent reverse factor; the abelian ternary classification only applies when that factor remains abelian.

The remaining coupled fixed-terminal target has trivial or nonperfect frozen quotient. Merely allowing a taller hypercenter over a perfect quotient cannot supply it.
