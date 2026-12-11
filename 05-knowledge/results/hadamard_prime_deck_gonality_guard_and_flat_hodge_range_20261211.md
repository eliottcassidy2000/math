# Prime deck action turns the flat-Hodge lattice read into actual gonality

The seminar's shortest-vector rule for paired tetrahedral weights measures the least degree of a deck-eigenfunction. Here it also gives **unrestricted gonality** in a square-root window. In that window a gonal pencil cannot drop the deck marking: a compositum of its deck translates either exhausts the function field too soon, or has too little genus to support the induced order-\(p\) action with a fixed point.

## Deck guard for a minimal pencil

Let \(C\) be a smooth projective complex curve of gonality \(d\) with an automorphism \(\tau\) of odd prime order \(p>d\) and with a fixed point. Suppose
\[
 g(C)>(d-1)^2,\qquad \frac{p-1}{2}>
      \left(\left\lfloor d/2\right\rfloor-1\right)^2 .
\]
Then the gonal pencil is unique and is preserved by \(\tau\).

Here is the compositum bound, including the factor cases. If the normalization of the compositum of some degree-\(d\) rational subfields inside \(\mathbb C(C)\) has index \(e\), its genus is at most \((d/e-1)^2\). Start with one rational field. If another is adjoined, write \(e_0\) for the previous index, \(a=e_0/e\), \(x=d/e_0\), so the two map degrees from the new normalization are \(a,ax\). The [Castelnuovo–Severi inequality](https://link.springer.com/article/10.1007/s40993-024-00543-4) applies on this normalization because the two fields now generate it, and gives
\[
 g_{\rm new}\le a(x-1)^2+(a-1)(ax-1)\le(ax-1)^2
\]
(the difference is \(a(a-1)x(x-1)\)). This proves the bound by induction without presuming that any two maps are jointly birational on \(C\).

Now adjoin the fields of all the deck translates of one gonal pencil. The compositum is deck-stable. Index \(e=1\) contradicts \(g(C)>(d-1)^2\). If \(1<e<d\), the induced action on its normalization \(C'\) still has order \(p\), since at most \(e<p\) automorphisms of \(\mathbb C(C)\) can fix the subfield pointwise. The image of the deck fixed point is fixed. Riemann–Hurwitz gives \(g(C')\ge(p-1)/2\) if \(C'\) has positive genus: for a sphere quotient the fixed-point count is then at least three, and for a positive-genus quotient the fixed point already suffices. But \(d/e\le\lfloor d/2\rfloor\), so the compositum bound rules out this positive genus. A rational \(C'\) of index \(e<d\) contradicts minimality of \(d\). The only outcome is \(e=d\), meaning the original field is deck-stable. To prove uniqueness, take the compositum of any two such stable rational fields and run the same index test. It cannot have index below \(d\).

## Exact small gonality for prime-sheet flat tetrahedra

Let \(p\ge5\) be prime. Consider a cyclic \(p\)-sheet cover with four distinct branch points and voltage multiset \(\{a,-a,b,-b\}\), with \(a,b\) units. All such covers have genus \(p-1\), the same integral deck module described in the seminar, and flat Hodge signature. Define
\[
 L_p(a,b)=\min_{1\le j<p} \big(\lVert ja\rVert_p+\lVert jb\rVert_p\big),
\]
where \(\lVert\cdot\rVert_p\) denotes the least absolute residue. If \((L_p(a,b)-1)^2<p-1\) and \(2 L_p(a,b)<p\), their actual gonality is exactly \(L_p(a,b)\).

For completeness, the minimum over deck eigenfunctions equals the displayed integer: an eigenfunction with character \(j\) has orders at the four fully ramified points congruent to the four signed residues. Then half the sum of the four minimal absolute orders is already a lower bound on degree. Choose the centered lifts, which sum to zero in opposite pairs; correcting the Kummer function's \(j\)-th power by a rational function of the base gives exactly those orders and no other zeros or poles. This gives an actual map of degree \(L_p\). If the true gonality \(d\) were smaller, it would satisfy the hypotheses of the prime deck guard with \(g=p-1\); in particular \(2(\lfloor d/2\rfloor-1)^2\le(d-1)^2\). Its unique pencil is consequently deck-stable. In a suitable coordinate the deck acts on its target by multiplication by a \(p\)-th root of unity, and not trivially (a deck-invariant function is a function of the original degree-\(p\) base map). Hence the pencil comes from a nontrivial deck eigenfunction, which is impossible below \(L_p\). At equality the same argument makes the gonal pencil unique.

In particular, fix \(m\ge1\) with \(m^2<p-1\) and \(2(m+1)<p\). The flat cover with weights \(\pm1,\pm m\) has gonality \(m+1\). The lattice minimum is \(m+1\) at \(j=1\). To verify no shorter vector, a nonzero first coordinate can be taken in the interval \(1\le x\le(p-1)/2\). If \(x\ge m+1\) it already pays the cost. If \(x\le m\), then \(mx\le m^2<p\); the unwrapped sum \(x+mx\) is at least \(m+1\), and the wrapped sum is \(x+p-mx\ge p-m(m-1)>m+1\). Thus a **single flat Hodge signature contains a consecutive range of actual gonalities growing like \(\sqrt p\)**, uniformly in the four distinct branch positions. The theorem does not claim to cover the entire upper shortest-vector range near \(\sqrt{2p}\), or composite sheet counts.
