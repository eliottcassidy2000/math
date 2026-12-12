# Exact elliptic Frobenius trace fibres at odd extension degrees

Let q=p^f. For an integer trace a of an elliptic curve over F_q write P_a(T)=T²−aT+q. A degree-d observation gives the unordered d-th powers of the roots of P_a. For **every odd d** and every two distinct admissible traces a,b, the observations agree exactly when

    3 | d    and    a²+ab+b² = 3q.

The complete nonsingleton fibres, when 3|d and d is odd, are:

| Field | Nonsingleton trace fibres |
|---|---|
| p≡1 mod 3 | Exactly two triples, both ordinary, and negatives of each other |
| f even and p≠1 mod 3 | Exactly two supersingular pairs {2√q, −√q} and {−2√q, √q} |
| p=3 and f odd | Exactly one supersingular triple {−√(3q), 0, √(3q)} |
| Otherwise | None |

If 3 does not divide the odd d, every fibre is a singleton. The statement is about base-field Frobenius polynomials, equivalently isogeny classes, not complete elliptic curves with an integral or polarized marking. It extends the [quadratic-twist criterion](https://github.com/eliottcassidy2000/math/commit/1a3670e731a065d65fe60c530f4233321451df42) to arbitrary elliptic trace pairs and gives the whole ambiguity count even when the two curves are not quadratic twists.

## Only a third-root phase can disappear at odd degree

If powers agree, choose matched roots α and β with α^d=β^d. The ratio β/α is a root of unity in a compositum of at most two quadratic fields; its Galois group has exponent dividing two. Its order is odd and its cyclotomic degree is at most four, so it is 1, 3, or 5. Order 5 is impossible since its cyclotomic field has cyclic Galois group of order four; order 1 gives a=b. Hence the ratio is a primitive third root ω or ω².

All roots of P_a have modulus √q, so the other root is bar(α). The two traces obtained by cubic rotation are b=ωα+ω²bar(α) and c=ω²α+ωbar(α). They satisfy b+c=−a and bc=a²−3q. Therefore b is one of those rotations if and only if a²+ab+b²=3q. Conversely a cubic rotation does give equal power multisets at d divisible by three. The cubic identity S_3(a)=a³−3qa provides a second check, and any degree-3 fibre is contained in {a,b,−a−b}.

## Ordinary fibres

If a is ordinary, p does not divide a. At a collision, (a+2b)²=3(4q−a²), so Q(α)=Q(√−3) since an ordinary α is not real. Equivalently α is an Eisenstein integer of norm q. If p≡2 mod 3, the norm relation modulo p forces both a and b to vanish modulo p (for p=2 the same anisotropy holds). If p=3, then a≡b mod 3; when they are nonzero mod 3 the left-hand side has valuation exactly one, whereas 3q has valuation f+1≥2. Thus p must split, p≡1 mod 3. In that case the Eisenstein integer ring has class number one and an ordinary element of norm q must generate the f-th power of one prime above p; if both primes divide it then p divides the trace. Fix a generator π of norm p. Up to conjugation all the candidates are the six unit multiples of π^f. Their six traces are distinct: if two gave the same trace their quadratic multisets would match, so the two chosen roots would be equal or conjugate, and conjugation moves the prime ideal support. Every trace is admissible by [Waterhouse, Theorem 4.1](https://archive.numdam.org/item/10.24033/asens.1183.pdf), since all are coprime to p and inside the Hasse interval. The cubic rotations partition them into two disjoint triples. No supersingular trace shares one of these fibres, since modulo p the norm relation makes p|a equivalent to p|b.

Example: at q=7 one triple is −5, 1, 4; each degree-three read has trace −20. Their negatives give +20. Thus a triple is needed even for ordinary elliptic spectra, not merely the quadratic-twist pair from characteristic three.

## Supersingular fibres

Use the list in Waterhouse's same theorem. If f is even, the traces ±2√q have cubic rotations ∓√q (repeated as traces) and conversely. The latter exist exactly when p≠1 mod 3; trace zero rotates to the noninteger values ±√(3q). If f is odd, the supersingular trace list is 0 and, for p=2 or 3, ±√(p q). Substitution into a²+ab+b²=3q gives precisely the characteristic-three triple and no others. Exact integer checks reproduced the table for 76 prime powers with p≤199 and q≤2000. The classification depends on arithmetic restrictions on the spectra, not on how extension degrees are realized by a singular fibre; it remains only a local recovery statement and does not prove descent of companions.
