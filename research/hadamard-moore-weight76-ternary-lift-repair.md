# The second ternary digit of a Moore equality shadow

Condition on a Moore graph of degree 57. Start with the weight-76 equality case in [Lagrange's odd-prime support bound](./lagrange-moore-odd-prime-eigenleg-support-76-77.md). This is the ternary counterpart of the [marked binary repair](./hadamard-moore-half-address-parity-lift.md). Neither the graph nor the equality shadow is asserted to exist.

**Claim.** A weight-76 shadow modulo 3 has **no +7 lift modulo 9**, irrespective of the number of added sites. A −8 lift modulo 9 requires **at least 20** new sites, hence support at least 96. Neither inequality asserts existence.

## The +7 obstruction is global

Let s be the signed indicator of the two shores, normalizing the choice of nonzero mod-3 scalar to +1. Then (A−7I)s is divisible by 3 on the entire graph. If x=s+3u lifted to the +7 kernel mod 9, symmetry would give sᵀ(A−7I)x≡sᵀ(A−7I)s mod 9, because sᵀ(A−7I) is already divisible by 3. But each mark has exactly its matching partner of the same sign and no other marked neighbor. Thus sᵀ(A−7I)s=−6·76≡3 mod 9. So no lift exists. By contrast the same scalar for A+8I is 9·76, zero mod 9. The rest of this note treats only λ=−8.

## Equality diagram and capacities

Both λ are 1 modulo 3, so Lagrange's equality description applies to either. The two 38-site shores have opposite nonzero residue, each induces a matching, and outside the support every vertex is empty, a cross-pair witness, or a homogeneous triple witness. Every cross pair has exactly one witness. Each shore has 228 triples and each mark belongs to exactly 18 of them.

Call an exterior site with nonzero residue modulo 9 a repair. Its residue is 3 or −3. Two different witnesses neighboring a repair cannot share a mark, by absence of squares. Thus a repair can touch at most one cross-pair witness for each named mark and at most twelve triples per shore. If it is itself adjacent to a mark, it cannot touch a witness containing that mark, by absence of triangles. A bad exterior equation has to touch a repair: the term λx at the site itself must also be counted in addition to the neighbor sum. To handle this, in the capacity count **include the repair vertex itself if it is a witness**. In that case its label is disjoint from all other labels counted, since a shared mark would form a triangle. The term at the site itself can indeed flip the equation because λ is a unit modulo 3.

## Mixed lifts on a shore

Index the cross-pair witnesses as a 38 × 38 matrix. A pair is bad before repairs iff its two marked residues modulo 9 are not opposite. At most r marks per row and per column can be bad if there are r repairs. If r≤18, the good sets of any two rows intersect, so all rows have the same marked residue and likewise all columns. If r=19 and there is more than one residue in a shore, good sets for distinct row values are disjoint, each of size at least 19. Hence rows and columns both split 19+19, into precisely two compatible residue values. There are 722 bad cross pairs. With 19 sites, each capable of covering 38 cross pairs, the full capacity is spent on exactly these pairs, so no bad triple can be repaired. In either shore its two values agree modulo 3 and differ by 3 or 6 modulo 9. A monochromatic triple in these refined colors never vanishes modulo 9. Of the two mixed compositions, at most one vanishes. Having all triples in that one composition contradicts the average: each refined color has 19 marks of triple degree 18, so its average incidence is 342/228=3/2 per triple. Thus the mixed case is impossible.

## Constant lifts and the last unused slot

It remains to treat residues a and −a, constant on the respective shores. All 456 triples are then bad. At most 19 repairs forces exactly 19, each covering twelve triples on each shore, without duplication. Therefore for every mark v exactly 18 repairs cover a triple containing v; precisely one repair remains.

**Self-reads cannot occur at the equality budget.** If a repair z itself labels a triple on one shore, the matching partners of those three marks are all distinct and outside its triple. None can occur in another triple covered by z: for mark v with partner v', and a triple witness t containing v', the cycle z–v–v'–t–z would have length four. So z would miss at least three marks on that shore, although twelve disjoint triples miss just two. This rules out repairs at triple witnesses, without overlooking their self-term.

Now each mark has at most one adjacent repair, since any adjacent repair is outside its 18 already used triple packets (by no triangles). For λ=−8 the equation at a mark already vanishes: its sole marked neighbor gives the same value, so (A+8I)x reads 9a there before repairs. A single extra neighbor of value 3 or −3 would spoil it. Thus no repair is adjacent to any mark, and all repairs are empty vertices.

For each mark, its unique path of length at most two to the one unused repair must then go through a cross-pair witness. It does not go through the matching partner (no repair touches any mark), and a triple would already be used. This cross-pair witness is touched by exactly one repair: from either of its marks there is only one unused repair. Its own coordinate is zero and its marked signs are opposite, so the single repair spoils its equation. This contradiction proves the bound of 20.

The same marked shadow therefore distinguishes the two integral eigenlegs even though their eigenvalues coincide modulo 3. The first leg fails the global symmetric pairing at the next digit; the second passes that pairing but cannot be repaired sparsely. This does not show that a weight-76 shadow occurs or that a −8 lift using 20 sites occurs.

## Exact lift from the two-rail plane

[Gauss's rail-plane calculation](./gauss-moore-weight76-integral-rail-plane.md) supplies a converse on existence of the −8 lift. Write t for the signed indicator of the homogeneous triple witnesses. Then As=s+3t and At=18s−2t. Thus s+6t modulo 9 is a −8 lift, with 456 added sites. Equivalently it is 5(2s−t) mod 9, the reduction of a literal integer eigenvector. Combined with the lower bound above, the minimum number of added sites lies in [20,456] whenever the equality diagram occurs. This does not turn the in-plane +7 failure into a claim about only that plane: the symmetric pairing excludes +7 lifts in the entire ambient lattice.
