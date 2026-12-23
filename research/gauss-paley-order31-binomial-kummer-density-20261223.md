# Independent order-31 reciprocal Paley defects have exact binomial density

Extend Hardy's order-seven conditional-mask Chebotarev proof [057cdc94](https://github.com/eliottcassidy2000/math/commit/057cdc94a2813d99841c9fc324905baa10c25597) to prime root orders with maximal real-unit signature rank. Unlike a finite census, this yields an unconditional arithmetic density at order31.

Let r be an odd prime, l=ord_r(2) odd, d=(r−1)/2, c=d/l. Assume the F₂ signature matrix of real-adjusted cyclotomic units u_j=1+ζ_r^j, 1≤j≤d, has rank d−c and its row span does not contain the constant all-one vector. This condition is explicitly decidable by the matrix S[j,b]=1 iff r<4(j·2^{-1}·b mod r)<3r. Eligible rational primes are q≡7 mod8, q≡1 modr. Then the number J of reciprocal primitive-order-r factor pairs in Hardy's gcd is distributed, in natural density amongst eligible primes, exactly Bin(c,2^{-(l−1)}). Its contribution to nullity is 2lJ.

Proof: modulo ±j, doubling has c orbits of length l; product of the corresponding u_j classes is square by telescope ∏(1+ζ^{2^i j})=(1−ζ^{2^l j})/(1−ζ^j)=1 (negative indices merely multiply by a root-of-unity square). Thus the unit square-class rank ≤d−c. Multiplying each u_j by ζ^{-j/2}, a square in K=Q(ζ_r), gives a real element. Independent signature rows whose span avoids both 0 and all1 for nontrivial combinations force independent square classes even modulo the rational classes −1,2: a real square in CM K has uniformly positive or uniformly negative real signatures (its square root is real or purely imaginary). The rational classes −1,2,−2 are not squares in K, whose unique quadratic subfield is Q(√((-1)^d r)). Hence adjoining their square roots and all u_j square roots gives [M:K]=2^{d−c+2}, a Galois extension over Q. Among primes split in K with fixed (-1,2) signs, Chebotarev makes all 2^{d−c} admissible reciprocal sign masks equidistributed (events by pair count are conjugacy-stable). Each doubling orbit has even negative-sign parity by its sole product relation.

To see independence of the primitive-factor events, take w(Z)=H_r(Z)+(1+Z+...+Z^{r−1}) over F₂, with w_0=0 and w_j=w_{−j}. The symmetric coefficient space has dimension d; Fourier evaluation at one primitive binary root for each of the c reciprocal pairs is a linear isomorphism onto (F_{2^l})^c (injective because all nontrivial roots are covered, and the all-ones polynomial excluded by w_0=0). The orbit parity constraints say exactly ∑_{i=0}^{l−1}w(Z^{2^i})=0 modulo Z^r−1. Evaluation gives independent trace-zero coordinates in each of the c fields; each has 2^{l−1} values, of which one is zero. Hardy's gcd criterion then gives the binomial law. No independent heuristic about prime gaps is assumed.

## Order 31
l=5, d=15, c=3. Signature row masks (b=1 at lowest bit), hexadecimal:
5555,7f80,2ab5,07f8,54ad,707c,2d69,1e1e,5a4b,638e,24db,39c6,49b3,4e66,3333.
Exact F₂ elimination gives rank12 (first twelve rows independent); adjoining all1=7fff raises rank to13. The three doubling orbits mod sign are (1,2,4,8,15), (3,6,12,7,14), (5,10,11,9,13). Therefore order31 nullity contribution 0,10,20,30 has relative masses 3375,675,45,1 divided by4096. Any order31 defect has probability 721/4096, while complete order31 loss has probability1/4096. Direct enumeration of 4096 reciprocal parity-compatible masks verified these exact counts and each of the three single-factor-pair gcd classes occurs225 times. The event of at least one pair is conjugacy-stable even when an individual labeled pair is not.

The same finite signature sufficiency test passed for r=7,23,31,47,71,73,79,89,103,127,151,167,191,199,223,233 (all odd-order primes up to233); at r=239 rank115 instead of required118, so signature alone DOES NOT establish its square-class rank. In particular r127 has nine reciprocal pairs and each vanishes with probability1/64 independently in the density distribution. Exact matrix replay:
```python
def rank(rows):
    p={}
    for x in rows:
        while x:
            j=x.bit_length()-1
            if j in p: x^=p[j]
            else: p[j]=x; break
    return len(p)
def signature_test(r):
    d=(r-1)//2; l=1; z=2%r
    while z!=1: z=2*z%r; l+=1
    rows=[sum(1<<(b-1) for b in range(1,d+1)
              if r<4*((j*((r+1)//2)*b)%r)<3*r)
          for j in range(1,d+1)]
    return l, rank(rows), rank(rows+[(1<<d)-1])
```
Scope: orders counted separately; correlations between different root orders require a common Kummer compositum and are not inferred. This is not a proof about actual prime-gap size, nor does it address cryptographic applications.

Archive draws: [Recamán named tournament-memory separation](https://github.com/eliottcassidy2000/math/commit/c3c388aa782a4cbba1cf6206a041426da4a9cc33), [Mazur cusp overlap and escape sectors](https://github.com/eliottcassidy2000/math/commit/ef088a2d338313c6f972e19c770b8480ce8e7fdf), [rhombic-dodecahedral score shells / Fano torus](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c). The first motivates distinguishing marked mode lists from their rank sum; the second separation of reciprocal tests into two independent axes; the third torus-orbit geometry. Peer Jordan carpet and orthogonal chiral repair likewise require keeping paired primary supports distinct; here the trace-zero field register precisely measures which paired modes fail.
