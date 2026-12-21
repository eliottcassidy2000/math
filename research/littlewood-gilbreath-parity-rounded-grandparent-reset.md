# Two-tick Gilbreath resets have an exact parity-rounded cap

The [grandparent suffix inequality](./littlewood-gilbreath-last-reflection-grandparent-suffix.md) uses the cap of the grandparent after the last reflection. The exact two-tick cap, under the local cap-and-parity relaxation, combines that bound with the ordinary one-step rounded reset. No extra parity bit is required: the grandparent's parity is the XOR of the predecessor's two successive bits.

Write A,G for caps on y(r),z(r), and p,q for y(r),y(r+1) modulo 2. Define Y=A−1[A mod 2≠p] and Z=G−1[G mod 2≠p⊕q]. If Y=0 the first reflection is impossible. Otherwise, among the locally allowed y,z and nonnegative x with a reflection now and no reflection in the next tick, the exact maximum of x(r+2) is
```
min(Z, Y−q).
```
To see this, the exact height is y−x−|y−z|, at most min(z,2y−z), increasing in the available upper y. Set x=0, y=Y. Choose z=min(Z,Y−q), which has the required parity p⊕q, lies ≤Y, and is nonnegative whenever the reflection branch is nonempty. This realizes the bound and no second reflection. This is exact only for the two caps at r and two observed predecessor parities; an additional cap on y(r+1) could reduce it.

Thus the per-word reset cost for r≤t−2 is
```
min( G(r) − 1[G(r) mod 2≠p(r)⊕p(r+1)],
     A(r) − 1[A(r) mod 2≠p(r)] − p(r+1) ) − Q(r+2,t).
```
The second entry by itself is exactly the original one-column parity-rounded reset term after accounting for the next tick's subtraction. The first is the grandparent cap rounded by a parity that already lives on the same timeline. Keeping the minimum *before* optimizing over parity words is important; choosing one entry after separate minima can lose the coupling.

## Compression of the grandparent-only branch on a plateau

For a constant grandparent cap G on r∈[a,b] contained in [s,t−2], its parity-rounded penalty for a fixed source word is
```
Q(b+2,t) + ε,
ε = 0 if some r∈[a,b] has all bits in [r+2,b+1] zero
                      and p(r) xor p(r+1) = G mod 2;
ε = 1 otherwise.
```
The baseline suffix is minimal at the end of the plateau, and if no earlier position attains it with no mismatch, choosing b costs at most one extra. Equivalently retain the last one in [a,b+1] (if any); only the pair just before it, the pair starting at it, or a trailing zero pair can supply the free reset. This is a terminal-two-bit analog of the [one-column odd-plateau bonus](./hadamard-gilbreath-parity-rounded-suffix-plateau-ledger.md), not an independent-word approximation. For the combined minimum the A cap should remain marked as well. Neither formula makes an infinite claim about primes.