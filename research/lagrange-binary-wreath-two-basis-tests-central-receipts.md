# Two basis comparisons force the binary wreath receipt to one bit

[Hadamard's sixth-rung center calculation](https://github.com/eliottcassidy2000/math/blob/ba769e3777926f2d77b049a6faf9edcd5c0cc525/research/elliptic-ternary-tournament-sixth-rung-wreath-collapse.md) uses equivariance under the full GL₄(F₂). In this exact model just **two named changes of basis** already force the answer; one never can. More generally for the binary wreath factor C₂^d wr C₂, d≥2, the best single basis test leaves exactly d bits, even when the abelianized receipt has arbitrarily many additional trivial inputs. The two-test bank leaves exactly one.

## What is being priced

In the notation of the sixth-rung calculation a central comparison must commute with the inner action and is an additive receipt f from the abelianization to the center of the previous group. After taking this reduction, the source is V⊕F₂^h and the target is V, with V=F₂^d. The trivial h coordinates include the outside involution and any extra fixed binary characters (h=3 in the ternary fifth group). This note measures the number of tests necessary to force the same central comparison space *within this reduced receipt model*. It does not claim that two transformations specify the whole automorphism group or establish an arithmetic consequence.

For a chosen bank B⊆GL(V), the admissible receipts are
```
End_{⟨B⟩}(V) ⊕ (V^{⟨B⟩})^h.
```
The first summand is the linear map on the changing direction; each trivial input independently takes a value in the fixed space. This separates extra inputs from genuine conjugation constraints.

A single test g has centralizer dimension at least d: put g in rational canonical form, with cyclic primary or invariant-factor blocks of dimensions d_i. The block-diagonal commuting algebra alone contains the polynomial maps of dimension d_i on each block, so it already contributes Σd_i=d. To attain equality, choose g=C the companion of an irreducible polynomial of degree d over F₂. Then V is the simple cyclic F₂[C]-module, its endomorphisms have dimension d, and it has no fixed vectors (d≥2). Thus the four-bit-to-one collapse cannot be certified by one comparison: in dimension four there are always at least four bits left.

For a second test use any nonidentity transvection T=I+uφ, where u≠0, φ≠0 and φ(u)=0. If a nonzero commuting map P of C also commutes with T, it preserves image(T−I)=⟨u⟩. Thus Pu=u. Every nonzero vector is cyclic for irreducible C, so commutation with C gives P=I on all V. The zero map also passes, and there is no fixed-vector contribution. Hence the bank (C,T) leaves just {0,I}, even though it need not be shown to generate the full basis group. This is an exact obstruction for equivariant receipts rather than a cardinality bound on the ambient bank.
