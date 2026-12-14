# Reciprocity triangles, Lucas masks and the missing integral sign

A literal comparison between two structures called triangular, with a precise boundary rule. Classical arithmetic input: Granville's [Eisenstein lattice proof of quadratic reciprocity](https://dms.umontreal.ca/~revealed/App8A.pdf). Archive ancestors: the [September binary sea and Fermat tower](https://github.com/eliottcassidy2000/math/blob/c790d5d7bd16abeadea99288e1272e60fb27b083/05-knowledge/results/gilbreath_fermat_platonic_20260926.md), the [October ternary Sierpiński tournament](https://github.com/eliottcassidy2000/math/blob/c790d5d7bd16abeadea99288e1272e60fb27b083/01-canon/theorems/THM-4754-three-adic-sierpinski-tournament-collatz-arc-flip-steiner-midpoint.md), and the [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2430e8d915adfb9c5af918bc0c322303adcd490c/abstract-concepts/moore-petersen-fermat-pollock-sierpinski-marked-register.md).

For distinct odd primes \(p,q\), take
\(R=\{1,\ldots,(p-1)/2\}\times\{1,\ldots,(q-1)/2\}\).
Write \(B(i,j)={\bf1}_{qi>pj}\) and \(C(i,j)={\bf1}_{qi<pj}\), extending them by zero off \(R\). There is no equality inside \(R\). Eisenstein's lemma identifies the exponent of \((-1)\) in \((q/p)\) with the number of \(B\)-sites modulo 2, and that in \((p/q)\) with the number of \(C\)-sites. The two counts add to \(|R|\), giving the reciprocity sign. The local identity is the stronger \(B\oplus C=1_R\).

Use sheared Rule 90, \(D_x=1+S_x\), \(D_y=1+S_y\), with \(S_x,S_y\) advancing by one in the indicated direction. Over \(\mathbf F_2\) put
\[
   K_{a,b}=\{(i,j): i\text{ is a binary submask of }a,\ 
                        j\text{ is a binary submask of }b\}.
\]
Lucas/Frobenius gives an exact translated read of \(D_x^aD_y^b B\) on \(K_{a,b}\), and
\[
 (D_x^aD_y^bB)\oplus(D_x^aD_y^b C)
    = D_x^aD_y^b1_R .
\]
At any address the right side is exactly the parity of the number of retained mask sites in the rectangle. If \(a+b>0\) and the whole stencil is inside, the two reads agree: the full stencil has \(2^{s_2(a)+s_2(b)}\) sites, an even number. Where the read differs, it is because the rectangle boundary restricts this stencil. This statement avoids identifying a geometric rotation of the two triangles with a sign transport on integers.

One-coordinate mod-\(p\) Lucas support has \(p(p+1)/2\) allowed digit pairs per scale in its input/depth grid. Consequently a depth-\(k\) \(p\)-adic block of side \(p^k\) has exactly \([p(p+1)/2]^k\) nonzero positions, growth exponent \(\log_p[p(p+1)/2]<2\). At 2 the familiar three retained subtriangles give exponent \(\log_2 3\); at 3 there are six retained digit squares, with nontrivial coefficients. These are sparse **additive** incidence masks, not a prime density theorem or a theorem about independent signs at distinct primes.

The line-slope distinction is instructive. For \(q/p\) and any finite read containing only \(1\le i\le I\) with no exact tie, \(|(q/p)i-j|\ge1/p\). Every slope within \(1/(pI)\) gives exactly the same signs on those sites. An interval of alternatives contains rational, irrational algebraic, and transcendental slopes; the finite mask sees none of those distinctions. Conversely the infinite rooted table for positive real slopes does determine the slope, since any two different slopes eventually straddle an integer at some \(i\). Likewise \(+z\) and \(-z\) agree modulo 2, but differ as signed integral data. A Legendre sign is multiplicative over \(\mathbf F_p^\times\) and becomes additive only *as an exponent mod 2*. The Gilbreath update \(|b-a|\) is additive only after (i) fixing the integer comparison sign or (ii) reducing mod 2 and forgetting magnitude.

Thus the reciprocity table supplies shared XOR gates and boundary cancellation. To obtain a proof device for Gilbreath one must also furnish a signed integer transport or lower-bound the toll of every surviving marked path. The [residue-exact splice](https://github.com/eliottcassidy2000/math/blob/34c40d24762f8aa844b0d4b06717370b899a967a/research/gilbreath_residue_exact_finite_splice_countermodel_20261214.md) proves why a family of finite congruence tables, even one that reproduces the full binary spacetime, does not itself supply that inequality.
