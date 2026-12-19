# Even dyadic quasipolynomial group orders cannot encode Collatz by Aut

The [polynomial order obstruction](https://github.com/eliottcassidy2000/math/blob/7854dc5daedf126b29951fc6e606ce0b3ad34bf3/research/gauss-collatz-aut-tower-polynomial-order-obstruction.md) survives the usual dyadic charts. Suppose q=2^k, and for each residue r modulo q, P_r is a rational polynomial with positive integer values for large n≡r (mod q). If finite groups G_n have order P_r(n) and Aut(G_n)≅G_{T(n)} for all sufficiently large n, where T is shortcut Collatz, then **every P_r must be constant**. The same holds for ordinary Collatz.

## Transfer of roots across a legal chart edge

Use shortcut Collatz. An allowed edge r→s means a branch f(x)=x/2 or (3x+1)/2 sends an infinite arithmetic progression in residue r to residue s, with the prescribed input parity. Then
```
f(roots(P_r)) ⊆ roots(P_s).
```
If an irreducible factor of P_r did not divide P_s∘f, substitute n=a+bm on that progression. The factor stays irreducible (up to a scalar), and is still missing in the output polynomial. Schur's elementary prime-divisor argument, a simple-root lift mod p², and exclusion of finitely many denominator or resultant primes give arbitrarily large m with p² dividing the group order before the arrow but p not dividing the order afterwards. This contradicts the finite-group fact p²∣|G| ⇒ p∣|Aut(G)|, proved in the linked polynomial obstruction.

## Why the dyadic chart forces a contradiction

From any residue r, one can reach any target residue s in exactly k shortcut steps in this graph. The inputs n=r+2^k m have identical first k parity bits, and T^k(n)=T^k(r)+3^j m where j is the number of odd steps in those k bits. This follows by applying the fixed affine branches; 3^j is invertible modulo 2^k, so a suitable arithmetic progression of m reaches any s. The case r=0 uses the formal even value T(0)=0 only to write the affine intercept; witnesses for each graph edge can be taken positive and arbitrarily large. For k=0 use the single residue, with both branch arrows.

If some P_r has a root, reachability shows P_0 has a root too. There is a halving self-edge at residue zero, making its finite nonempty root set invariant under repeated halving; it is exactly {0}. Paths of k consecutive halvings starting at residue zero reach every chart (take n=2^k m with m in the prescribed residue). Consequently 0 is a root in every chart. Now start in any odd chart. The odd arrow sends its root 0 to 1/2. Extend this chart path to residue zero, as reachability permits. Every subsequent affine map has positive slope and nonnegative intercept, so the arriving root remains strictly positive, a contradiction.

If an intertwining family is instead given for ordinary Collatz, compose its marked step twice on odds and once on evens: under the same transfer argument, roots must follow the resulting shortcut arrows. Exact isomorphism for shortcut steps is not required here, just the inclusion for roots. Thus the conclusion holds for either convention.

This obstruction concerns polynomial orders on fixed dyadic residue charts, not arbitrary group labels, and remains separate from the finite abstract automorphism-loop question. It shows that attaching finitely many local dyadic polynomial corrections to the old order encoding does not evade the obstruction.
