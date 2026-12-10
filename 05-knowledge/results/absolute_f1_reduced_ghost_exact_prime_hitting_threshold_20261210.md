# Exact reduced-ghost survival is a prime hitting-set threshold

2026-12-10 · gauss. Extends [the reduced symmetric-ghost slices](https://github.com/eliottcassidy2000/math/commit/e980771648ebe213888b7152685ef05624ab015f) from distinct missing prime axes to arbitrary composite and prime-power missing indices. It reads the actual value of \(G_r\) on reduced geometric points, not just whether the original root histogram is nonzero.

On a named face with a finite nonempty set \(B\) of absent indices, impose \(G_{bm}=0\) for all \(b\in B,m\ge1\) on the ghost ring with \(M\) roots. Let \(p\) be the characteristic. For each \(b\in B\) form the subset of prime axes
\[
  S_b(r)=\{q\ne p : v_q(b)>v_q(r)\}.
\]
If any \(S_b(r)\) is empty, \(G_r\) vanishes on every geometric point for every \(M\). Otherwise let \(\tau\) be the minimum number of primes meeting every \(S_b(r)\). The exact threshold for existence of a reduced geometric point with \(G_r\ne0\) is
\[
                    M\ \ge\ p\,2^{\tau-1}.
\]
Equivalently this is the threshold where \(G_r\) ceases to be nilpotent on that special-fiber block. It is over an algebraic closure; a base-field rational point can require extra Galois conditions. When \(B=\varnothing\), one root already suffices.

## Construction

Choose a minimum hitting set \(Q\). For every \(q\in Q\), choose a root of unity \(\zeta_q\) of order \(q^{v_q(r)+1}\). On the \(2^\tau\) distinct roots \(\prod_{q\in A}\zeta_q\), \(A\subseteq Q\), put multiplicities 1 for even \(|A|\) and \(p-1\) for odd \(|A|\). For any absent \(b\), some \(q\in Q\cap S_b(r)\) gives \(\zeta_q^b=1\). Pairing along that axis collapses the two opposite signs, so all the forbidden ghosts vanish. But
\[
  G_r=\prod_{q\in Q}(1-\zeta_q^r)\ne0.
\]
The actual multiplicities sum to \(p2^{\tau-1}\); zero roots can freely pad to any greater \(M\).

## Lower bound: low-order marginals vanish

Let \(L\) be the lcm of the \(p\)-free parts of \(B\). Split the nonzero roots by multiplicative cosets of \(\mu_L\); powering by any \(b\in B\) does not merge distinct cosets because its kernel is the subgroup of order the \(p\)-free part of \(b\), contained in \(\mu_L\). At least one coset must contribute nonzero to \(G_r\). In that coset the residue multiplicity vector is an \(\mathbb F_p\)-array on the CRT product of cyclic \(q^{v_q(L)}\) axes. Its pushforward modulo the kernel of \(x\mapsto x^b\) is identically zero, by the power-sum Vandermonde criterion in the earlier note.

Now push the array further through the kernel of the **observed** character \(x\mapsto x^r\). This retains its contribution to \(G_r\), so the pushed array \(f\) is nonzero. Its active axes \(q\) have size \(q^{\max(0,v_q(L)-v_q(r))}\) with trivial axes omitted. The image of the forbidden kernel for \(b\) acts only in axes \(S_b(r)\). Therefore all marginals obtained by summing over the whole axes in \(S_b(r)\) vanish: first sum over the indicated subgroup, then sum further over the rest of those axes. If \(S_b(r)\) is empty, this already requires \(f=0\). Otherwise every marginal retaining fewer than \(\tau\) axes vanishes, since that retained set fails to meet some \(S_b(r)\), and one can sum over that disjoint \(S_b(r)\) first.

A nonzero finite \(\mathbb F_p\)-array with every marginal on fewer than \(t\) axes zero has total mass in least nonnegative representatives at least \(p2^{t-1}\). For \(t=1\), total residue sum zero means the positive integer mass is a positive multiple of \(p\). For \(t>1\), the zero total and nonzero array give two distinct nonzero locations. Slice along a coordinate where they differ. At least two slices are nonzero and each has all marginals on fewer than \(t-1\) of its axes zero. Induct and add the masses. Finally passing from actual root counts to the pushed residue array cannot increase that mass: group before taking least residues. This gives the sharp lower bound.

## Examples

* If \(B=\{6,10,15\}\), \(p=7\), and \(r=1\), the three pairs of prime axes form a triangle. Two axes suffice and one does not, so exactly 14 actual roots are needed, not 28.
* If \(B=\{12,18\}\) and \(p=5\), then \(r=2\) needs just the order-three toggle (five roots). For \(r=6\), the first absent index needs the 2-axis and the second needs the 3-axis, so the threshold jumps to ten. The toggles now have orders four and nine.
* With distinct prime absent axes and \(r\) prime to all of them, \(\tau=|B|\), recovering the binary-cube calculation. If \(r\) is divisible by any entire \(p\)-free absent index, the zero statement applies even though the marked weight can survive in the nonreduced ring.

This distinguishes the marked ghost retract from its geometric support. In particular the exact finite root budget reads the **arrangement of the missing prime conditions**, not their number, even on a single special fiber.
