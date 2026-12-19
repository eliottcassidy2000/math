# Full congruence first-hit transfer with constant multiplicity

Combine [equal-time congruence steering](euler-collatz-exponential-first-hit-full-congruences.md) and [first-hit entropy transfer](gauss-collatz-exact-first-hit-cylinder-entropy-transfer.md). If N(H,X) counts shortcut first hits of 1 at H from seeds ≤X and N_C restricts to one fixed congruence class C, then there are constants D,K,J>0 depending only on C such that
```
N_C(H+D,KX) ≥ N(H,X)/J
```
for every H,X. This removes the factor H+1 and applies to every fixed modulus, not just the dyadic classes. In particular the 1.33 exact-time bound transfers to every congruence class.

Strip initial halvings from a source counted by N(H,X). If the first odd number is prime to 3, use it as anchor q; otherwise go through its single odd move and following halvings until the next odd number, which is prime to 3. Its first-hit time t fixes the removed length l=H−t. The old seed has one of the distinct receipts
```
2^l q, or 2^(l−j)(2^j q−1)/3 with 1≤j≤l.
```
Thus there are at most l+1 choices and each old seed is ≥q·2^l/6.

The equal-time bank has fixed prefix length h, odd count s, and for each q and L=l+D−h selects one prefix word. Its repair exponent a lies in one residue class modulo P=lcm(ord_m(2),2·3^(s+ell)), in the notation M=2^k 3^ell m. Indeed the first low ternary choice a0 can be fixed as a function of q,L; the bank word, output representative b, and deeper CRT class are then all fixed. Every representative 2≤a≤L gives a valid repair, with output (2^L q−2^(L−a))/3. Choose D large enough that L≥l+P+2 and that this output exceeds 2 and every b in the prefix bank even for q=1. Thus there are at least floor((l+1)/P)+1 repairs; each is distinct and yields first hit H+D. The odd part of the prefix output has accelerated successor q, so no other anchor gives the same seed.

Within a fixed q, order the at most l+1 receipts (including ones invalid or outside the height cutoff if desired) and assign successive batches of at most P receipts to separate repairs. The height of every repair is O_C(2^L q), bounded by K times the old height since L−l is fixed. Thus J=P works. The exact-time residue channel can transmit the old inverse exponent up to a fixed ambiguity, rather than forgetting it and paying a loss growing with H.
