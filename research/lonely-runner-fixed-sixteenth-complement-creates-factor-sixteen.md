# Adding complements can deepen joined-runner torsion at exactly 1/16

For every positive even K with 7∤K, there is a two-speed clock at exactly radius 1/16. Its bad and safe banks separately have the same row cokernel, but their joint bank deepens one factor of 2 to 16. This differs from [the one-hit orbit model](https://github.com/eliottcassidy2000/math/blob/6b2cbea10575b414a084577f1dc70af7edec1946/research/ramanujan-joined-crt-complement-repair-conflict-coloring.md), where adding a complement removes rather than inflates the largest torsion factor.

Put w=7K, n=8w, P=n+1. The CRT time clock has P rows and n columns. Define u mod n by u=2 mod 7 and u=1 mod 8K. Use speed 1 and the CRT unit with coordinates (1 mod P,u^(-1) mod n). In the three banks the exact cokernels are
```
bad alone:  Z^(w−2) ⊕ (Z/2)^(14K)
safe alone: Z^(w−2) ⊕ (Z/2)^(14K)
joint:      Z^(w−3) ⊕ (Z/2)^(14K−1) ⊕ Z/16.
```
Before the join there is no factor of 4. The new factor does not arise from an extra independent torsion direction: one free direction becomes finite and ties to one existing order-two direction.

## Physical clock and repeated row block

At the strict bad radius the base interval has wP−1 consecutive times. All long rows have w consecutive column marks (P=1 mod n), every start occurs, and exactly one row, at row address 0, has w−1 marks. Complete this short row by adding column x_*=w/2 or −w/2, according to which end is chosen. Its class mod w is x_*=w/2, fixed under u since it is 0 mod 7 and u fixes the companion coordinate.

Each base row has at most w=7K marks, and hence all its marks are distinct mod 8K. Their u-images cannot collide with images of different base marks. Thus the physical joined bad matrix is the integer product AC, where A is the single-speed interval matrix and row x of C marks {x,ux}. The companion-coordinate device follows [Shannon's fixed-radius construction](https://github.com/eliottcassidy2000/math/blob/94868be49d55c2d66a36a60a1ec0f74e31441a04/research/lonely-runner-fixed-radius-crt-orbit-torsion-disjoint-rows.md), but here the strict endpoint gives only one short row rather than every short start.

Project columns mod w. The fiber has eight sites. In coordinates (x mod 7,x mod 8K), one can choose the eight sheets by a common enumeration of the lifts of x mod K. This choice commutes with u, which only acts on the 7-coordinate. Thus C acts by the same matrix D on each sheet. D has K singleton blocks and 2K odd triangle blocks I+shift, so Q=coker D=(Z/2)^(2K). In Q the all-ones vector gives one nonzero bit per triangle.

## The two rows that remain after differences

Adjacent long windows differ by e_x−e_(x+w). Their span before multiplication by C is exactly the seven difference sheets, with reference sheet 0. Hence after taking differences and quotienting we have Z^w ⊕ Q^7. The short row differs from its full counterpart by one fixed coordinate e_(x_*), which we can kill in the free sheet; choice of sheet does not affect this since x_* is fixed and carries no Q torsion. Another long bad row reduces to c=1·D in the free sheet, with entries 1 at fixed sites and 2 elsewhere. By adjusting with long-row differences it has zero Q component. This proves the bad formula, because even after killing e_(x_*) there is a fixed site left.

The global all-ones row J has free projection 8·1 and torsion projection the seven copies of the all-ones class in Q. For safe rows the differences give the same seven difference sheets and short-coordinate relation. The remaining long relation is now J−c, with free vector 8·1−c having entries 7 and 6. Both occur after removing x_* because K≥2, so the relation is primitive in the free part. Its torsion component is absorbed by eliminating this free generator, giving the safe formula.

To keep both banks is to adjoin J to the bad lattice. The image of 1 in the quotient of the free sheet by c and e_(x_*) is primitive: on one surviving fixed and one nonfixed coordinate, the form (2,−1) kills c and takes value 1 on the all-ones vector. The free part of J is therefore 8 times a primitive generator a. Its torsion part is a nonzero element b of the elementary group Q^7. The new relation 8a+b=0 gives one factor of 16 rather than independent factors 8 and 2. This proves the third formula.

**Exact check.** Verified the actual physical Boolean union against the integer product at all time points of the first two clocks K=2,4 (63,056 positions). For K=2 the clocks are 113×112 and the speeds 1,9041. The proof gives the full integral cokernels, not just finite-field ranks. The individual single-runner matrices are not full rank here, but their nonzero Smith factors are units by [the winding formula](https://github.com/eliottcassidy2000/math/blob/c0aa1dabc18a6cec8c76bcd2761d108475b51eb6/research/lonely-runner-crt-interval-tensor-smith-winding.md).

**Archive lenses.** The [clock versus cokernel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) and [Lagrange's tied orbit kernel](https://github.com/eliottcassidy2000/abstract-structures/blob/044778f2378f6533a210d82872ac50782c884325/abstract-concepts/runner-safe-bank-canonical-kernel-odd-orbit-inflation.md) suggest detecting the extension class instead of comparing orders. [March nested tournament quotients](https://github.com/eliottcassidy2000/math/commit/bbf953fb21378a22384bcf2c3a706c4ddb482e36) suggest retaining a compatible sheet frame; [late-summer incidence forest](https://github.com/eliottcassidy2000/math/commit/444196b19e631410709d9b731f02f6dd66b0218c) supplies the difference pivots; [October intercept shifts](https://github.com/eliottcassidy2000/math/commit/cf47d8595837f9cac21c6f95ce05f09ea11e3d80) motivate preserving the lone truncated window. The extension here is in the **combined** bank, not variable-radius safe-only inflation. It does not settle arbitrary inflation depth at 1/16 or the Lonely Runner conjecture.
