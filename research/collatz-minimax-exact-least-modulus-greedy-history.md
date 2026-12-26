# Exact minimal minimax modulus on both inverse conventions, via unique greedy carry history

Finishes the eventual period question left open in [charter/shortcut inverse precision separation](https://github.com/eliottcassidy2000/math/commit/ec60600c7ab459f65e78a381dddbbbf00a2dbf75). **Proved:** for every depth D>=1, the eventual least period of the large-root predicate "there exists a backward path of depth D wholly <= its starting vertex" is
    shortcut: 3^ceil(D log_3 2)
    charter: 2·3^ceil(D log_6 2).
Both signs epsilon=±1. This is eventual periodicity once the stated finite-height cutoffs apply. The actual minimum endpoint value, unlike the Boolean predicate, is not periodic.

## Common h-odd certificate

For the shortcut E(x)=2x, O(x)=(2x−epsilon)/3, require all multiplicative prefix slopes <=1. Every path of length D that is safe must have at least h=ceil(D/log_2 3) O's. Conversely any safe prefix ending at its h-th O can be padded by E and remains safe. Furthermore every such safe prefix has length <=D: before its last O its length j satisfies 2^j/3^(h−1)<=1, so length after the O is <=floor((h−1)log_2 3)+1<=D by the definition of h. Thus the eventual Boolean predicate depends ONLY on h, and is the existence of a legal slope-safe prefix with h O's and ending O (no irrelevant trailing E). Prior proof gave sufficiency of period 3^h. We show necessity.

Let A_h be the residue set mod3^h with such a certificate.

## A unique history leaving a forbidden ternary child at every h

Construct by induction an explicit residue class mod3^j with exactly ONE legal slope-safe prefix ending at its j-th O, and whose terminal slope s lies in (1/3,2/3]. Start at j=1. E at beginning is unsafe, so O is forced and admissible for exactly one residue mod3 (2m≡epsilon); s=2/3. This is unique.

Suppose the j-step history is unique on its class. Before reaching the (j+1)-st O, only E edges can be inserted. At current slope s, the number b of consecutive E's that can be taken while safe is 0<=b<=floor(log_2(1/s)), which is either 0 or 1 since 1/3<s<=2/3. The endpoint after the j-th O depends on the next root ternary digit by an affine permutation mod3: adding 3^j to the root changes the endpoint by 2^length, a 3-adic unit. In particular one child digit makes this endpoint 0 mod3; no next O is possible after any number of E. Of the two nonzero child digits, the b=0 gate and b=1 gate (if allowed) occupy distinct digits, since doubling flips a nonzero residue modulo three. Thus the parent class has between one and two admissible children, never all three; each admitted child has a unique history because its prefix was unique and its b is determined.

Choose the child with maximal allowable b. Its new slope is s·2^b·(2/3), again strictly above 1/3 (maximality implies s2^b>1/2) and <=2/3. This completes the induction, including explicit control of all possible alternate legal paths, not merely one word.

For j=h−1 (or directly for h=1), we have found a parent mod3^(h−1) whose three lifts mod3^h are not all equally feasible. Therefore the predicate is not invariant under adding 3^(h−1). Any positive period of a Boolean function already periodic mod3^h must have gcd(period,3^h) a period (use translation powers in the finite cyclic group). Hence every period is a multiple of 3^h. This proves exact least period for the shortcut.

## Charter correspondence and parity

Charter E=2x, O=(x−epsilon)/3 with O allowed only at even x≡epsilon mod3. The first step on a safe path must be O, hence the root is even. Write it as m_charter=2m_shortcut. A shortcut E maps to charter E, and each shortcut O maps to the charter pair OE:
    charter O(2x) = (2x−epsilon)/3 = shortcut O(x);
    charter E restores twice the new shortcut vertex.
For the last O omit the restoring E, so a shortcut certificate with j O's corresponds bijectively to a charter certificate with j O's, ending in O and with each interposed mandatory E retained. Between pairs, extra E counts and safety inequalities are identical. The intermediate charter O drops below the corresponding doubled root automatically; a restoring E is safe exactly when the shortcut endpoint is safe. At the last O this shortcut safety also follows directly because its pre-O slope was <=1 and O lowers it by 2/3.

The depth relation for h O's is j_charter=j_shortcut+h−1. Before the hth O the shortcut length is <=floor((h−1)log_2 3), hence charter length after the final O is <=floor((h−1)log_2 6)+1<=D whenever h=ceil(D/log_2 6). As before, padding with E proves equivalence to the depth-D minimax predicate. The even-root classes are exactly twice A_h mod 2*3^h, and no odd root succeeds. Therefore every period must be even; dividing it by 2 must preserve A_h, forcing a multiple of 3^h. The exact least period follows.

The same argument gives a nonprobabilistic witness for the last necessary ternary digit: a unique slope-safe history, with terminal slope maintained in the fixed interval (1/3,2/3], always leaves its zero-residue child forbidden. This is different from the full-tree witness exploiting consecutive O's, and is valid for the smaller minimax precision. Neither period or residue calculation implies descent. For a finite-height bound, use m>3^D on the shortcut rails and m>2^(D+1) on the charter rails from the linked carry proof.
