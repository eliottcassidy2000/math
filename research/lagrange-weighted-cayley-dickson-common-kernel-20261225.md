# A Cayley–Dickson bank with arbitrary simultaneous 2- and 3-primary depths

Use the Cayley–Dickson convention (a,b)(c,d)=(ac−bar(d)b, da+b bar(c)). In dimension 32, take the common input kernel of left multiplication by e₁+t e₁₀ and e₁+s e₁₈. For any u≥3 and v≥0, set c=2^(u−1)3^v, t=1+c, and s=1+2c. Over every commutative unital ring R the kernel is naturally isomorphic, after naming the coset roots below, to

    R[2]^4 ⊕ R[2^u 3^v]^4,

where R[d]={x:dx=0}. The same summands are realized inside every higher doubling, on the lower 32 coordinates. This is an extension of the [unweighted common-input register](https://github.com/eliottcassidy2000/math/commit/e31a31fa2d2b9a62812ff02c4cb059074eafeee5), not an arithmetic transition in a Collatz orbit.

## Signed replay

Let L(i,k) in {±1} be the sign of e_i e_k. For e₁+w e_j, d=1 xor j, let σ_j(k)=−L(1,k)L(j,k xor d). The equation at output 1 xor k reads x_k=w σ_j(k)x_(k xor d). An edge imposes 1−w² if its two σ signs agree, or 1+w² otherwise. The graph of two multipliers splits into squares with shifts 11 and 19. Write their ordered sites as r,a,b,z with a=r xor 11, b=r xor 19, z=r xor 11 xor 19. The four signs for j=10 are read at (r,a,b,z), and those for j=18 at (r,b,a,z):

    r  a  b  z   signs10  signs18
    0 11 19 24   +--+     +-++
    1 10 18 25   -+-+     -+--
    2  9 17 26   -+-+     -+++
    3  8 16 27   -+-+     -+--
    4 15 23 28   --++     --++
    5 14 22 29   ++--     ++--
    6 13 21 30   --++     --++
    7 12 20 31   ++--     ++--

One reproducible recursion for this table: start L(0,0)=1, and on doubling a lower sign table of size h, put C(x)=1 for x=0 and −1 otherwise. The low/low quadrant is L(i,j); low/high L(j,i); high/low C(j)L(i,j); high/high −C(j)L(j,i), with i,j the low indices. This is direct substitution in the product convention.

On squares 0–3 the two edges of the s-multiplier have opposite determinant types. Each vertex on these squares is already killed by one of s²±1, so s is its own inverse up to sign on the relevant annihilators. The t-edges likewise transport in both directions since t² is ±1 on either endpoint. Thus a root inherits both s²−1 and s²+1 as annihilators and is killed by 2. Conversely on R[2] all signs and odd weights act as one, so every such root works.

On squares 4–7 all determinants are of minus type, and the sign products along the two length-two routes agree. The two multipliers therefore force the root into R[gcd(t²−1,s²−1)] and impose no further condition: both weights square to one there, and transport around the square is consistent. Since c is divisible by four,

    gcd(t²−1,s²−1)
      = c gcd(c+2,4(c+1))
      = c gcd(c+2,4)
      = 2c.

This proves the kernel description. At u=3,v=1 the nontrivial Smith factors of the stacked map are four 2s and four 24s, the other 24 factors being one. The 3-primary part is a genuine common input, not separate witnesses for the two multipliers. The lower 32 coordinates remain an invariant direct summand at higher doublings because the two XOR shifts never change the higher bits, and the lower sign table is unchanged.
