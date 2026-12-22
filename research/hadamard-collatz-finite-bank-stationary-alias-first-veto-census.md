# Arbitrarily deep finite odd-table return aliases; exact first-veto census

2026-12-22. This extends the stationary-shadow and marked-carry comparisons. It is a theorem about finite observers, not a proof of Collatz convergence or a counterexample to it.

## 1. A fixed rising word passing any prescribed finite bank at all depths

Use the shortcut map (x/2 if even, (3x+1)/2 if odd). The four-letter blocks A=1110 and B=1101 have maps (27x+19)/16 and (27x+23)/16. Every prefix of either has slope >1 and nonnegative carry, hence for positive x every actual prefix rises above its block head.

Given a finite set S of odd primes, choose m≥5 with m≡5 mod11, relatively prime to the order of 27/16 modulo each p in S other than 3 and11. This is possible by imposing m≡1 modulo the lcm of the prime-to-11 parts of these orders and then using CRT. Put exactly one B anywhere among m−1 copies of A. Let D=27^m−16^m and H=D/11. The word's affine carry is

    C=19H+4·27^i·16^(m−1−i),

where i is the number of blocks after B. Since 27−16=11, v_11(D)=1+v_11(m)=1. This follows by binomial expansion, or LTE. Modulo 11 both blocks have common slope 1 and shifts 6 and9, so C=0 mod11 by m≡5. At every prime dividing H the additional term is a unit, because H is coprime to 2,3,11. Therefore the reduced fixed-point denominator is exactly H>1. It is coprime to S: outside 3 and11 the order of 27/16 exceeds one and does not divide m.

This is a single fixed word for the whole bank, not a word changed at every precision. For any product M of chosen prime powers, the rational fixed point −C/D belongs to Z/M. Impose this residue and the unique parity-cylinder class modulo 2^(4mk) for k packet repetitions. CRT produces arbitrarily large positive integer starts realizing those marked words. Every prefix stays above its packet head, and every packet-boundary value is equal modulo M. The starts can change with depth and repetition count. No infinite integer trajectory or actual positive cycle is asserted.

### Quantitative all-small-prime variant

For K≥2 take P to be the product of all primes ≤K except 11, and m=1+tP with t∈{1,...,10} chosen for m≡5 mod11 (increase t by11 if necessary to make m≥5). Then m is odd and every prime divisor of m exceeds K (11 does not divide m). If p|H, the order d of 27/16 mod p is >1, divides m, and is odd. Thus d>K, and 2d|p−1 because p is odd. All denominator primes exceed 2K+1. This gives an explicit bound for the word length required to evade a whole initial segment of possible modulus sizes, without assuming a prime distribution theorem.

For m=5, H=(27^5−16^5)/11=1,209,121, which is prime by exhaustive trial division through its square root. Every placement of the single B gives exactly this denominator. Thus every odd modulus smaller than 1,209,121 (not merely a particular finite prime bank) admits a stationary reading, whereas that prime itself vetoes the marked packet. Every depth at every *other* odd prime admits a stationary reading. There is a simple adaptive veto: use the single composite odd modulus H, without factoring it. The congruence D x=−C mod H is impossible because C is a unit modulo H.

## 2. Shortest repair at prime 11

At j blocks with b B's the shift modulo 11 is 3(2j+b). No j=1,2,3 allows a return; at j=4 exactly b=3 does. The four words have D=465905, reduced denominator 42355=5·43·197. At every precision 11^e with e≥2 there is one starting class modulo 11^(e−1) per word; for e=2 and A in positions 1,2,3,4 the classes are 6,8,10,1. Exact actual check: BBAB takes 41051 to 332903 in 16 shortcut steps, all prefixes above 41051. Difference =291852=121·2412, not divisible by 1331. CRT supplies positive starts for every precision.

## 3. Exact first bad odd modulus among all prefix-slope-rising words through length 26

For every binary word of length L, write the affine map as (3^o x+C)/2^L. A fixed residue modulo M exists precisely if gcd(M,|D|) divides C, D=3^o−2^L. Thus, when D does not divide C, the *least positive odd modulus vetoing the return* is

    V=min_{p|D, v_p(C)<v_p(D)} p^(v_p(C)+1).

A composite modulus cannot give an earlier veto because a failing prime-power factor is itself a veto. This test distinguishes the valuation needed on the carry from the smallest prime in the reduced denominator.

I enumerated every strict prefix-slope-rising word through length 26: 3^(number of 1's in each nonempty prefix)>2^(prefix length). These words are actual realizable finite parity cylinders; the strict slope ensures every positive start in the cylinder stays above its head. This is a specified subclass of all words having some finite ascent, not a general descent bound. Total 2,264,815 nonempty words. For each length I factored the possible D by exhaustive odd trial division and evaluated V exactly for every nonintegral word.

| length | rising words | nonintegral | largest least veto | maximizers |
|---:|---:|---:|---:|---:|
|1|1|0|—|0|
|2|1|0|—|0|
|3|2|0|—|0|
|4|3|2|11|2|
|5|4|3|7|3|
|6|8|6|179|4|
|7|13|12|601|5|
|8|19|18|1931|6|
|9|38|36|31|1|
|10|64|63|1163|30|
|11|128|126|4513|55|
|12|226|224|179|42|
|13|367|366|50857|130|
|14|734|733|3299|173|
|15|1295|1293|144379|485|
|16|2114|2113|111611|961|
|17|4228|4227|273641|20|
|18|7495|7493|21839|46|
|19|14990|14989|608383|604|
|20|27328|27327|1209121|550|
|21|46611|46609|2685817|17636|
|22|93222|93220|10456158899|20|
|23|168807|168806|1271069|430|
|24|286581|286579|22343|14|
|25|573162|573161|453339077|379|
|26|1037374|1037373|10393244339|36413|

In particular, m=5 of the preceding bank construction attains the maximum first veto at L=20, shared by 550 words. The maximum over ALL lengths through 26 is 10,456,158,899, at L=22. This is the prime 3^21−2^22, independently checked by exact trial division. Example word 1101111111111111111111 has C=15,105,204,767 and D=10,456,158,899, with C mod D=4,649,045,868. It therefore passes every odd modulus below that enormous prime and every depth at other primes. This is an exact obstruction on a 22-step word.

Replay (Python):

    from functools import lru_cache
    N=26
    @lru_cache(None)
    def factors(D):
        r=D; out=[]; p=3
        while p*p<=r:
            q=1
            while r%p==0: r//=p; q*=p
            if q>1: out.append((p,q))
            p+=2
        if r>1: out.append((r,r))
        return out
    rows=[[0,0,0,0] for _ in range(N+1)]
    def walk(k,o,C):
        if k:
            R=rows[k]; R[0]+=1; D=3**o-2**k
            if C%D:
                R[1]+=1; candidates=[]
                for p,q in factors(D):
                    if C%q:
                        z=p
                        while C%z==0: z*=p
                        candidates.append(z)
                v=min(candidates)
                if v>R[2]: R[2]=v; R[3]=0
                if v==R[2]: R[3]+=1
        if k==N: return
        if 3**o>2**(k+1): walk(k+1,o,C)
        if 3**(o+1)>2**(k+1): walk(k+1,o+1,3*C+2**k)
    walk(0,0,0)
    print(rows)

The actual replay used exact safe integer arithmetic (3^26<2^53 and carries within that range) and the 22-step prime and carry were independently replicated using BigInt.

## Archive connections and implication

- [Stationary-shadow sharp height](https://github.com/eliottcassidy2000/abstract-structures/blob/071f32ca9aaa29f33bd861e448d2466ca1065649/frontier/collatz-odd-table-stationary-shadow-sharp-height.md): the quantifiers can be reversed. A bank fixed before the word cannot certify return by reading more deeply.
- [Neményi's rising blocks and ternary decoder](https://github.com/eliottcassidy2000/math/commit/cbc82298d9c42a6cd74cf33e4efb56eecebf8aa0): the two named blocks are actual positive runs, not formal residues alone.
- [Euler's cut-invariant denominator test](https://github.com/eliottcassidy2000/math/commit/6a64254f06d862095d5b9e1d8bd339519dcb0ed6): the marked carry selects the prime-power veto; the census measures its worst finite size.
- [Littlewood's Paley edited-block denominator](https://github.com/eliottcassidy2000/math/commit/bb51a49158f7e044c8387d4ad9cfdd2a331e82f6): the single-edit cyclotomic direction can survive as one huge prime factor. The full bank-evasion statement here uses the particular 11 cancellation.
- [Two-center gcd exclusion](https://github.com/eliottcassidy2000/math/commit/ff1978fbbec2efc269ec1500c49382b3917b086b): the new construction strengthens the local alias obstruction independently of the two-run unit-center classification.

To turn this into a proof of descent, compare *actual integer* lift and height, or select a modulus adaptively from the marked carry; the stationary residue bank alone cannot do it. This says nothing about the truth of Schanuel or the existence of an absolute shtuka.
