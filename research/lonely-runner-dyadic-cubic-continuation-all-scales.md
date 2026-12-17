# Three physical continuation guards suffice on every dyadic grid

The [character-sumset law](https://github.com/eliottcassidy2000/math/blob/b444f9ebabc7b8d1e661b4fd1f6646622c9ca845/research/lonely-runner-dyadic-continuation-degree-sumset-law.md) repaired large odd primes; the [verified dyadic range and good prime classes](https://github.com/eliottcassidy2000/math/blob/36b19ca2d170bf5447b974d9501b995f014b8069/research/ramanujan-lonely-runner-dyadic-continuation-prime-classes-and-16384.md) handled small primes up to a finite height. **There is no upper cutoff for sufficiency:** through degree three the physical continuation rows span the full integer phase lattice at every dyadic grid N≥16.

In fact the statement holds for the translates of **every** sign vector f on a cyclic 2-group of order n=N/4 satisfying f(i+n/2)=−f(i), with physical Boolean indicator (1+f)/2. This is an all-grid upper bound on the continuation degree, not a universal degree-two obstruction or a Lonely Runner proof.

## Frobenius decimation bounds the missing odd modes

Fix an odd prime p. Put B=2^v₂(p²−1) and H=min(n,B), so H is a power of two and H/2≤p+1. Write t=n/H. A primitive n-th root ζ in an algebraic closure of F_p has degree **t over F_(p²)**. For n≤B that is immediate. For n>B, the order of p² modulo n is n/B: p²≡1 mod B, and squaring adds exactly one to the valuation of (p²)^(2^j)−1 because the other factor is 2 mod 4. Thus 1,ζ,…,ζ^(t−1) are independent over F_(p²). The same is true with ζ replaced by any of its primitive powers.

Write the first-half sign polynomial of degree <n/2 as

    F(X) = sum_(r=0)^(t−1) X^r F_r(X^t).

Every F_r has H/2 coefficients, all ±1. For odd a, the argument ζ^(ta) lies in F_(p²) and is primitive of order H. If F(ζ^a)=0, independence implies F_r(ζ^(ta))=0 for **every** r. It suffices to keep the r=0 slice. Each primitive H-th root has exactly t primitive n-th roots over it, so a bound on the missing fraction for one slice is a bound on the full tower. This uses the named slices, not an assertion that independent local phases lift.

## The short sign determinant rules out loss of half the odd modes

Set M=H/2. For any ±1 polynomial G of length M, the negacyclic multiplication matrix modulo X^M+1 has determinant equal, up to sign, to the product G(α) over the primitive H-th roots. This is nonzero over Q and is divisible by exactly 2^(M−1) at 2: writing G=1+⋯+X^(M−1)+2Q and J^M=−I gives

    (I−J)G(J)=2[I+(I−J)Q(J)].

The bracket is invertible mod 2 since I−J is nilpotent there, and det(I−J)=2. Hadamard bounds the absolute odd determinant part by 2(M/4)^(M/2). If at least M/2 primitive H-th roots vanish mod p, separability and extension of scalars give nullity at least M/2, hence p^(M/2) divides that odd determinant part. This is impossible: M≤p+1 and p≥3 imply p/(M/4)≥3, while M≥2 and 3^(M/2)>2.

So strictly more than half the odd modes survive, at every p and every n, regardless of the signs. If S is their support, each even b is in S+S because S and b−S intersect in the odd coset. Adding any member of S then gives all odd modes in S+S+S. The character-sumset law proves full cubic rank at every odd p. At p=2 the [integer pivot bank](https://github.com/eliottcassidy2000/math/blob/0295331a78cdacbf1481a920bbc5b74bcb9ccb39/research/lonely-runner-pivot-continuation-tensor-no-dyadic-smith-loss.md) already works in degree two; its proof uses only the same antiperiodic sign condition. Full rank modulo every prime proves saturation of the integer continuation lattice.

The compression is absolute for sufficiency (degree three at every height), but does not imply one unimodular square subbank at every height, nor an all-grid lower bound of three. Those remain separate questions.
