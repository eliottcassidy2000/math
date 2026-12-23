# Two-sided marked matrix completion: exact rank spectrum (rotation 210)

Source: [210, Gowers U4 polynomial inverse](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/README.md), specifically the distinction between a row erasure and a column erasure. Independent exact matrix-gluing lemma, not a proof of the source theorem or a claim about computational recovery.

Fix the three blocks C,P,Q in the marked matrix

    M(Z) = [ C P ]
           [ Q Z ],

where Z is a by b. Let c=rank C, r=rank[C P]-c, s=rank[C;Q]-c. Then the complete rank spectrum as Z varies over a field is c+r+s+j for 0<=j<=min(a-s,b-r). More strongly, there is an affine surjection from the completion space to Mat_(a-s,b-r), with rank(M)=c+r+s+rank(image), and every fiber has dimension ab-(a-s)(b-r).

Proof. Perform invertible row/column operations in the marked core to make C diag(I_c,0). Clear the first c columns' entries below and rows' entries on the right. This simply translates Z by the known Schur product. After removing those pivots, the remaining array is [0 P'; Q' Z'] with ranks r and s on the two arms. Independent row and column changes within the four shores reduce each arm to identity pivots. Their rows and columns remove the entries of Z' in the corresponding s rows and r columns with no effect on the other (a-s) by (b-r) entries. Those entries are arbitrary. In intrinsic terms the residual is the restriction to ker(P') followed by quotient by im(Q'). The affine translation is essential; one cannot in general erase the raw lower-right block in the original frame.

Over F_q, the number of completions of residual rank j is

    q^[ab-(a-s)(b-r)] *
    product_(i=0)^(j-1) ((q^(a-s)-q^i)(q^(b-r)-q^i)/(q^j-q^i)).

Indeed rank-j maps factor through a j-dimensional space, where the full-rank factors have the displayed product counts and every map has exactly |GL_j| such factorizations. Minimum-rank completions are exactly one affine fiber. The three marked blocks determine the entire affine residual map, not just its dimension. If a-s=b-r=1 the missing direction is exactly one field element (one bit at q=2).

Integral version. Suppose the core and the two post-core arms have all nonzero Smith invariants 1 (on the common integral lattices). All the operations above then use unimodular matrices and integer translations, so M(Z) is integrally equivalent to diag(I_(c+r+s), R(Z), zeros), with R an affine integral projection having a split surjection. This gives the full Smith profile of the mixed direction, simultaneously at every prime, in a single chart. No independent prime-by-prime pivot relabeling is needed. If the pivot hypothesis fails, such an integral equivalence need not hold: C=[2], P=Q=[1] is already a warning, as det(M)=2Z-1 is odd and never zero for integral Z despite the rational minimum-rank completion Z=1/2. This explicitly separates local rank from marked integral height.

Example: a=b=4, c=4, r=s=0 in an 8 by 8 chart: 16 independent residual directions, not 64; if c=1,r=s=3, exactly one survives. For q=2 the 2^16 possibilities in this latter case split into two equally large rank classes, 2^15 each. This resembles the lone mixed register in Kaczynski's missing-offset cycle without identifying the two spaces.

Exact finite replay (binary): all 3834 partial boards of positive core dimensions, total height and width each <=3, all 5506 completions; minimum and cardinality checked by Gaussian elimination, zero mismatches. The proof works for all fields.

Archive roots: [marked sheet gluing dimension](https://github.com/eliottcassidy2000/math/commit/3aaeda539962bc222991090f60147976329775cc), [signed half-edge quotient](https://github.com/eliottcassidy2000/math/commit/0134a5f70c9c8b55e5262c023cfa6818b114bd16), [Pfaffian star-affine filtration](https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a). This is an exact arithmetical comparison lemma; it does not establish global absolute shtuka existence.
