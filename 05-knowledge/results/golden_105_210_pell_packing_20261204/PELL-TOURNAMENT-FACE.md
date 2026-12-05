# The legal four-vertex face is the Pell sum–product triangle

This extends the [consecutive sum–product proof](CONSECUTIVE-SUM-PRODUCT.md) and the [four-vertex common-contact cube](../chanpak_mahler_backward_port_20261205/six-contacts-four-vertex.md). There are two exact marked isomorphisms below: a *face* for the three moves, and a *full cube* for prime-packet switches. They are not conflated.

## The two legal side moves and their third move

Let \(n=T_k=k(k+1)/2>0\), \(S=2n+1\), \(P=n(n+1)\). The consecutive pair \(A=(n,n+1)\) has sum \(S\) and product \(P\). Its unique norm mate with sum \(S-2\) is \(B=(n-k-1,n+k)\), with product \(P-4n\). Require positivity of both coordinates. Put the four candidates into one square of choices:

| Bits \((x,y)\) | Chosen sum and product | Pair, if legal |
|---|---|---|
| \(10\) | \(S,P\) | \(A=(n,n+1)\) |
| \(11\) | \(S,P-4n\) | \(C=(n-h,n+h+1)\) when \(2n=T_h\) |
| \(01\) | \(S-2,P-4n\) | \(B=(n-k-1,n+k)\) |
| \(00\) | \(S-2,P\) | impossible |

The bit \(x\) selects the larger sum; \(y\) selects the smaller product. In this order the discriminants of \(A,C,B,D\) are \(1,16n+1,8n+1,1-8n\). Thus the corner \(C\) is integral exactly when \(2n\) is triangular; positivity of \(B,C\) holds at every simultaneous Pell value from \(n=105\) onward. The other intermediate \(D\) is not merely nonintegral: it has negative discriminant. Therefore
\[
A\xrightarrow{\text{keep sum}}C\xrightarrow{\text{keep product}}B
\]
is a forced legal order for those two specified coordinate updates. The reverse order is impossible. The norm diagonal \(A\leftrightarrow B\) is the third move. These two side moves are not claims of unit increments in the original integer labels.

In coordinates \(X=S_{\rm chosen}^2,\ Y=2P_{\rm chosen}\), the four points form an exact Euclidean square of side \(8n\), because \(S^2-(S-2)^2=8n\) and \(2P-2(P-4n)=8n\). The norm is \(X-Y\). The isometry swapping the bit axes exchanges \(A,B\), fixes both \(C,D\), and interchanges the two side-move types. The norm diagonal itself lies on \(X-Y=\mathrm{constant}\). This square is in the *output* chart \(X,Y\), not the operand plane \(a,b\).

## A genuine isomorphism of marked faces

Fix \(1\to2\to3\to4\) and the forward long chord \(1\to4\). The two remaining chords \(13,24\) have backward bits \((x,y)\). Take a tiling to be legal here when it has a directed triangle. The four masks are:
* \(00\): transitive and excluded;
* \(10\): triangle with a sink, \(3\) Hamilton paths;
* \(01\): triangle with a source, \(3\) Hamilton paths;
* \(11\): strong, \(5\) Hamilton paths.

The arc reversal on \(24\) is the side \(10\to11\), mapped to preservation of the sum. The reversal on \(13\) is the side \(11\to01\), mapped to preservation of the product. The axis reflection of the rooted tiling swaps \(13,24\). On this face it interchanges the two side types, fixes \(11\) and the excluded corner \(00\), and exchanges \(10,01\). Accordingly its nontrivial diagonal maps to the norm diagonal. **It is an isomorphism of the square with a marked diagonal, labels, and one deleted corner.** It is not merely an equal cardinality, and it does not say that Hamiltonian path totals compute the sum, product, or norm. The choice of predicate is transparent: the excluded tiling is the only one in the face with no circulation.

At \(n=105\) this is the actual triangle \((105,106)\to(85,126)\to(90,119)\). The middle pair spends 420 of product while keeping 211 fixed; the last move keeps 10710 fixed and lowers the sum to 209. The missing corner \((209,11130)\) has discriminant \(-839\).

## One Pell stage gives three different primitive triangles

Write \(A_0=2h+1\), \(B_0=2k+1\), so \(A_0^2-2B_0^2=-1\) and \(T_h=2T_k\). The first primitive triangle is \((h,h+1,B_0)\); its angle doubling gives \((A_0,8n,8n+1)\), whose even leg is exactly the side of the output square.

The *operand* norm diagonal gives a different primitive rotation. Use signed complex representatives \(Z_A=-n+(n+1)i\) and \(Z_B=(n+k)+(n-k-1)i\). The exact identities
\[
2Z_A=(i-1)(k-i)(k+1+i),\qquad
2Z_B=(1+i)(k-i)(k+1-i)
\]
give, with \(\ell=k+1\),
\[
\frac{Z_A}{Z_B}
=i\frac{\ell+i}{\ell-i}=\frac{-2\ell+i(\ell^2-1)}{\ell^2+1}.
\]
For the Pell sequence, \(B_0\equiv1\bmod4\) by its recurrence, hence \(k\) is even and \(\ell\) is odd. The rotation is therefore the signed primitive triple
\[
\bigl(\ell,\;(\ell^2-1)/2,\;(\ell^2+1)/2\bigr).
\]
The gcd after reduction divides both \(\ell\) and \((\ell^2-1)/2\), so the triple is primitive. The ordered odd legs \(\ell\) start \(1,3,15,85,493,\ldots\); \(\ell=1\) is degenerate, and \(\ell=3\) gives the \(3,4,5\) rotation but only a zero-adjoined arithmetic face. At the first positive face the three roles are
\[
(20,21,29)\quad\text{(Pell input)},\qquad
(41,840,841)\quad\text{(output square side)},\qquad
(15,112,113)\quad\text{(operand rotation)}.
\]
This is why 41, 29 and 15 all turn up without needing to identify their roles.

For the Moore comparison, if \(t=\sqrt{4d-3}\) is integral, the nonprincipal adjacency eigenvalues of a diameter-two Moore graph are \((-1\pm t)/2\). The trace and dimension give \(t\mid d(d-2)\), and \(16d(d-2)=(t^2+3)(t^2-5)\), so \(t\mid15\). Among the **positive Pell-face rotations**, \(\ell=15\) is the only leg that passes this filter. This singles out the \(d=57\) arithmetic candidate; it gives neither existence nor nonexistence of the graph. The \(d=7\) leg 5 does not arise in this particular Pell family.

## Optional full-cube lift using the same 105/106 pair

The face is the correct size for the three moves. For a different exact lift to **all eight tilings**, use the odd leg \(L=105\cdot106/2=5565=3\cdot5\cdot7\cdot53\). Primitive triples of fixed odd leg \(L\) are precisely the choices of coprime packets \(u v=L\) followed by
\[
b=|v^2-u^2|/2,\qquad c=(v^2+u^2)/2.
\]
Indeed \(c\pm b\) are the two squares of the coprime odd factors, with the unordered roots recovered uniquely. Fix the factor containing 53, and let the three chord bits record placement of 3, 7 and 5 relative to that marked factor. One chord reversal transfers one prime packet. This is a cube isomorphism with all eight triples, retaining the *mark* on \(u,v\) before ordering. In signed coordinates \((c+(v^2-u^2)/2,c-(v^2-u^2)/2)=(v^2,u^2)\), each packet move scales one entry by \(p^2\) and the other by its inverse, preserving their product \(L^2\). These are product-preserving moves in the light-cone coordinates, not extra Euclidean rotations.

The axis flip exchanges the 3 and 7 placement bits, and chord complement transfers all three nondistinguished packets. Thus the two blue complement lines are exactly the pairs with 3 and 7 on the same factor, and the two black lines have those primes separate. This realizes the full marked cube and its color involutions without pretending that a three-corner arithmetic face accounts for all eight tiles.
