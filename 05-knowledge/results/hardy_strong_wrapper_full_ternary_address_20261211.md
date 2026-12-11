# Full ternary address for the Collatz strong wrapper

The [same-count pad construction](collatz_wrapper_derivative_mod9_20261211.md) selects the second ternary digit. The same literal six-vertex pads control **every** further digit, and two small anchor boards determine the parity-dependent image. This is a depth theorem, not a claim of an efficient-in-depth compiler.

Fix a dyadic class modulo 2^a (odd), a ternary precision e≥1, and a fixed internal board B whose Hamilton count is a ternary unit. At every sufficiently large exact order N:
* if N is odd, the strong-wrapper counts cover all and only classes divisible by 3 modulo 3^e;
* if N is even, they cover all classes modulo 3^e.

In both cases the choices are independent of the dyadic class, and retain every fixed divisor of B as an all-port divisor of the wrapper. For instance ordinal powers of the old nine-vertex board retain any fixed power of 5. The fresh pad overhead is at most 6(3^(e−1)−1) vertices, plus at most five for a ternary anchor. Add the transitive filler and the threshold of the existing mixed exact-order compiler.

## Exact principal-unit step

For a nonempty tournament U let H(U)=P_U(1) and J(U)=P_U(2), with P the slot polynomial. Both multiply under ordinal joins. The wrapping operation a→U→b→a gives H(W(U))=H(U)+J(U), and retains the fixed divisors of P_U. A transitive filler of t≥a vertices makes J(U) vanish modulo 2^a, so H(W(U))≡H(U) there.

Euclid's masks 18509 and 3514 have the same order six and the same H=23, with J=272 and 296 respectively. Their ratio is 296/272=37/34. It satisfies v₃(37/34−1)=1, and hence has exact order 3^(r−1) among principal units modulo 3^r (binomial expansion gives v₃((37/34)^(3^j)−1)=j+1). If J(U) has valuation b, take 3^(max(e−b−1,0))−1 such pad slots and switch j of them. With the rest of U fixed, H(U) stays *exactly* constant and J(U) traverses its entire principal-unit coset at precision 3^e. Consequently the wrapper hits exactly the lifts of H(U)+J(U) mod 3^(b+1) at that precision, provided b<e. If b≥e it has no ternary effect. This also proves the pad count is sharp when only these two pads are used with the rest held fixed: j has one possible value per count of switched copies.

## Anchor selection and parity

For a ternary-unit board V the polynomial parity gives J(V)/H(V)≡(−1)^|V| mod 3. Build U by ordinal-joining B, a suitably large mixed-compiler board A with H(A) a ternary unit, filler, the pads, and one anchor if needed. The mixed compiler can prescribe H(A) mod 3 independently of its dyadic residue; use the latter to divide away the fixed odd Hamilton factors.

* For N odd and no anchor, U has odd order so H(U)+J(U)≡0 mod 3. The pad orbit covers that whole coset. Necessity for every odd-order wrapper follows directly from odd polynomial parity.
* For N even, no anchor, the two choices of ternary-unit H(A) give either unit value of H(U)+J(U) mod 3. Pads cover all lifts.
* For N even and desired valuation exactly one, adjoin the five-vertex tournament of lexicographic mask 76. It has H=15 and J=120. Both valuations equal one and (−1)^5(J/3)/(H/3)≡+1 mod 3. Since the total order of U is even, J(U)/3≡H(U)/3≠0 mod 3. Choosing H(A) mod 3 gives either nonzero value of (H(U)+J(U))/3 mod 3; pads cover all lifts.
* For N even and desired result divisible by 9, adjoin the directed triangle. Here H=3, J=12, so the corresponding signed ratio is −1 mod 3. Thus J(U)/3≡−H(U)/3 mod 3, and the pads cover all lifts of zero mod 9. These last two branches also cover precision e=1 (where both reduce to zero).

Pad/filler/anchor orders are fixed before selecting A, so the underlying exact-order compiler supplies the requested size. Anchor product and outer wrapping preserve every fixed divisor inherited from B. For an odd-start shortcut Collatz word with k steps and s odd moves, Y=(3^sH+c)/2^k; encode the word and any compatible terminal dyadic prescription in H mod 2^a as before. The odd N construction reaches all terminal ternary residues modulo 3^(s+e) in its single affine class modulo 3^(s+1); the even N construction reaches all lifts of the affine class modulo 3^s. No claim about arbitrary stopping times.

## Small-anchor verification

For a labeled board, compute h(S) by endpoint Hamilton subset DP, with h(∅)=1. Then J=Σ_S h(S)h(V∖S), since P(2) counts ordered covers by two paths including empty paths. On the four masks (3,2),(5,76),(6,18509),(6,3514), with n first, this gives (H,J)=(3,12),(15,120),(23,272),(23,296). These values were independently obtained by enumerating the complete boards through size six in the slot search.
