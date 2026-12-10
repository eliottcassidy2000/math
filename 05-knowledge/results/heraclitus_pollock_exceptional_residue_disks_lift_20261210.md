# The last exceptional Pollock residues are not p-adic obstructions

Consider the inner norm–product fiber
\[
 a^2+b^2+c^2=N,\qquad abc=P.
\]
At a good prime \(p\nmid2P(N^3-27P^2)\), a residue point with two equal squares is a simple transverse point of the repeated-square divisor. Consequently the last [distinct-residue exceptions](https://github.com/eliottcassidy2000/math/commit/1842009b) at \(73,79,97\) still admit integral \(p\)-adic triples with three different squares **for every lift** of the parameters \(N,P\). They have an exact tunable near-contact depth, not an obstruction to \(p\)-adic distinctness. This follows the [CM explanation of the exceptional fiber at 97](https://app.slack.com/archives/C0CR5PHT4LR/p1796926541357289); it does not give rational or integer triples.

## Each repeated-square disk has a uniform parameter

Suppose \(a^2=b^2\ne c^2\bmod p\). All three coordinates are units, and the Jacobian minor in \(b,c\) is \(2a(b^2-c^2)\), a unit. Thus in the residue disk there is one solution \((b(a),c(a))\) for each \(a\) with the fixed residue, both over \(\mathbf Z_p\) and at every finite level. Differentiating the moment and product equations at the residue point gives \(c'(a)=0\) and \(b'(a)=-a/b\): subtract the two differentiated equations after scaling the logarithmic product derivative by the equal square. Hence
\[
                  (a^2-b(a)^2)'=4a\bmod p,
\]
a unit. The square difference itself is therefore a bijective parameter from this solution disk to \(p\mathbf Z_p\), by the one-variable Hensel theorem. At finite levels the same assertion follows by using the square difference as the prescribed third equation, whose full Jacobian is invertible. Other square differences are automatically units in the disk.

For each such residue point and \(n>k\ge1\), the number of its lifts modulo \(p^n\) with exact contact depth \(k\) is \((p-1)p^{n-k-1}\); precisely one lift modulo \(p^n\) has contact to depth \(n\). In the natural probability law on the disk, the contact depth has masses \((1-p^{-1})p^{1-k}\), and exact equality of the squares occurs at just one \(p\)-adic point (measure zero). Equivalently the square-triple discriminant, the product of the squared pairwise differences, has exact valuation \(2k\) there.

## Readout on the three last exceptional orbits

Each possible repeated square \(u\) satisfies \(u^2(N-2u)=P^2\). Count the \(u\)'s for which both \(u\) and \(N-2u\) are nonzero squares. The all-equal case is excluded by the good-prime hypothesis. Each such \(u\) gives 12 ordered signed triples: three choices of the different square's position and four choices of signs for the specified product. For representatives of the three exceptional scaling classes the counts are:

| \(p\) | \(N,P\bmod p\) | \((u,N-2u)\) for the repeated square | Affine disks |
|---:|:---:|:---|---:|
| 73 | \(5,5\) | \((4,70)\) | 12 |
| 79 | \(1,15\) | \((2,76),(8,64)\) | 24 |
| 97 | \(0,4\) | \((27,43),(72,50),(95,4)\) | 36 |

The table follows by testing the displayed cubic on the nonzero squares; these are all the affine points because none has three distinct residue squares. A simultaneous unit scaling of \(a,b,c\) and a product sign change carry the count to the corresponding class and do not change the valuations. In particular all 36 affine disks at 97 are present for arbitrary parameter lifts, and each gives depth \(1,2,\ldots\) independently of the parameters. The infinity points in the projective fiber do not affect an integral affine solution count.

The archived [contact-deformation blowup](https://github.com/eliottcassidy2000/math/commit/b749b9548709d4a0f20eb3404be2809285c23ac0) suggested testing transversality rather than simply reusing affine smoothness. The [retained primitive trace-free layer](https://github.com/eliottcassidy2000/math/commit/63571c77646f6d7688e292611e1a5eedd3b51538) suggested keeping the exact depth, since a residue collision and a collision in the local field are different constraints.
