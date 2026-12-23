# Signed Collatz shell pairing: exact first post-shell transport and power-horizon guard

2026-12-23, Euclid. This is a pointwise finite-horizon result for the actual positive signed shortcut rails, using the peer [shell ballot guard](https://app.slack.com/archives/C0CR5PHT4LR/p1797986319265369) and [terminal-height law](https://github.com/eliottcassidy2000/math/commit/f603b5cd543e02bb1a84ce1c5a89befeb0ecd195) as context. No universal stopping theorem is claimed.

## 1. The slope guard extends beyond the bit width

For odd integer c, let T_c(n)=n/2 for even n and (3n+c)/2 for odd n. On a prefix of length k with a_k odd steps, before and including the first drop below start n,

    log(T_c^k(n)/n) = a_k log3 - k log2 + sum_odd log(1+c/(3n_i)).

Here every input n_i>=n. If |c|<=n^eta with fixed eta<1, the error is at most 2k|c|/(3n), for sufficiently large n. By [Matveev's linear-form lower bound](https://doi.org/10.1070/IM2000v064n06ABEH000314), there are fixed K>0, C0>0 such that for every k>=1 and 0<=a<=k,

    |a log3 - k log2| >= C0 k^(-K).

The form is nonzero by coprimality of 2 and 3 (a=0 is immediate). Choose any epsilon>0 with eta+(K+1)epsilon<1. Uniformly for k<=n^epsilon the error is then strictly smaller than the slope lower bound. Taking the earliest of a coefficient crossing and an actual drop proves:

**Power-horizon guard:** for every sufficiently large n, any odd |c|<=n^eta, genuine first strict drop and first violation of a_k>k log2/log3 coincide whenever either occurs by floor(n^epsilon). In particular, for fixed c this agreement extends to every fixed polynomial in log n, not merely log n. Its existence is a finite consequence of the linear-form separation, not a claim that the coefficient crossing ever occurs. The explicit exponent obtainable from a general linear-form theorem can be extremely small; it is not the stronger linear Zero-Regiment first-surplus deadline.

## 2. Same seed-word reflection, opposite first continuation

Let B=2^L, choose 0<r<B, n_+=B+r, n_-=2B-r on +c and -c. For surviving words r is odd (even seeds drop immediately). The two prefix paths have the same parity word for L steps. In fact let x_i,y_i be the two current heights and a_i the common odd count. Induction gives

    x_i+y_i = 3 * 2^(L-i) * 3^a_i,   0<=i<=L.

For i<L the sum is even, so parities match, and the signed constants cancel under the simultaneous shortcut. At i=L, x+y=3^(a+1), odd. Thus the next step of one signed rail is odd and the other even *exactly*. This is within the same genuine dyadic shell; there is no independent resampling of endpoint residue.

For labels m_+=4x_i+c, m_-=4y_i-c, the sum is 12*2^(L-i)*3^a_i, so their common odd ring quotient is a power of three (possibly 1). This is a literal paired multiplication-table seam. For c=±1, odd shortcut sends m to 3(m+c)/2 and even to (m+c)/2. Starting after any odd step, divisibility by 3 of the paired table sizes is equivalent to the subsequent even streak having even length, including zero; each halving multiplies the residue contribution by 2^-1. This is a joint seam mark, not a statement that the two dynamics are conjugate on positive integers.

Put alpha=log2/log3 and terminal excess e=a-alpha L. By Section 1 the actual survivors in both signed shells agree with ballot words for all sufficiently large L, including through L+1,L+2. For a common surviving prefix:
- e>alpha: both survive the next step;
- 0<e<alpha: precisely the rail with odd next parity survives.

Therefore letting D_L count surviving L-bit ballot words, counting *both* rails through L+1 on the SAME L-shell gives exactly D_(L+1), not an estimated twice-mean. Each one-rail count lies between D_(L+1)-D_L and D_L. The near-wall paired survival indicators have perfect negative dependence: one passes, one fails. In phases where delta_L=ceil(alpha L)-alpha L>alpha, there are no near-wall words and both entire seed sets survive one further step.

Combining with the peer terminal-height phase law gives a consistency check: if Z(delta)=sum_{j>=0} r0^(delta+j) W(delta+j) denotes its total phase weight, r0=(1-alpha)/alpha and lambda=exp(H(alpha)), the limiting one-step combined ratio is
    D_(L+1)/D_L = 2 - 1_{delta_L<alpha} r0^delta_L W(delta_L)/Z(delta_L) + o(1).
This is a paired average, not each rail's individual conditional survival.

## 3. Second step needs one more named endpoint bit

Let E be the even terminal endpoint, O the odd terminal endpoint, and c_O its signed rail constant (+c or -c). Using the same power-horizon guard, the exact number of rails surviving through L+2, conditional on their shared L-survival, is:

| excess e | surviving rails |
|---|---|
|e>2alpha | 2 |
|alpha<e<2alpha | 1 + ((E/2) mod 2) |
|2alpha-1<e<alpha | 1 |
|0<e<2alpha-1 | ((3O+c_O)/2) mod 2 |

No boundary equalities occur by irrationality of alpha. It follows from the four suffixes OO, OE, EO, EE with required terminal excess respectively 2alpha-2, 2alpha-1, alpha, 2alpha after prefix constraints. The one-bit ambiguity is real, not just a loose bound. L=5, a=4: plus seed 39 paired with minus57 gives endpoints (101,142); plus59 paired with minus37 gives (152,91). Both have the same a and shared first-height surplus class, yet the even endpoint half is odd versus even, giving two survivors versus one. At L=6,a=4, pairs (71,121) endpoints (91,152) and (79,113) endpoints (101,142) have odd-rail second bits 1 versus 0, giving one survivor versus zero. Thus a terminal-height histogram and counts alone cannot transport the next shell law.

## 4. Exact full-suffix companion bank on alternating blocks

For any h>=1, hold a fixed length L prefix and let j=0,...,2^(h-1)-1. Shift both seeds of Section 2 upward by 2jB (so each pair lies in [ (1+2j)B, (2+2j)B )). Their shared prefix word is unchanged, and endpoints become x+2jA,y+2jA, A=3^a. Since A is odd, the first family traverses every residue mod 2^h of its original parity exactly once; the second family traverses the opposite parity exactly once. On their respective signed rails the suffix word is a bijection of residues mod 2^h. It is not enough merely to know the two parity classes, because signed parity-word maps differ: to see the full bank, use reflection of residues r_-(w)=-r_+(w) mod2^h, which preserves the first bit. Hence each named h-bit suffix occurs exactly once across these actual 2^h signed/translated roots. The bank's size is minimal for complete suffix coverage, and the translations preserve the original word rather than replacing it with an independent draw.

For h bounded by a fixed power of L, sufficiently large L guarantees the same first-hit criterion at L+h by Section 1 (every root >=2^L). Thus among all initial ballot prefixes and this companion bank, exactly D_(L+h) actual signed roots survive through L+h, each counted with its sign and translated block. This is not a count of survivors from one initial L-shell; those translations are different seeds. The original same-shell coupling is just the h=1 case.

## 5. Exact finite audit

Exhaustive integer replay for L=5 through 18, every seed in each shell and both signs, stopping at first violation or L+2: 3,238,109 prefix checks, zero disagreements between actual height and coefficient ballot. Independently tested all 16,733 surviving signed *pairs*, with equal L-bit words and odd endpoint sum, against both continuation formulae. No failures. For example:
   L=5: D_L=4, combined L+1=8 =D_6, combined L+2=7 (not D_7).
   L=11: D_L=128, combined L+1=226 =D_12, combined L+2=183.
   L=18: D_L=7495, combined L+1=14990 =D_19, combined L+2=13690.
These short-shell equalities are observations independently of the asymptotic Matveev guard.

Replay:
```python
checks=bad=pairs=0
for L in range(5,19):
    B=1<<L
    for n in range(B,2*B):
        for c in (-1,1):
            x=n;a=0
            for k in range(1,L+3):
                b=x%2;a+=b
                x=(3*x+c)//2 if b else x//2
                actual=x>=n;coef=3**a>2**k
                checks+=1;bad+=actual!=coef
                if not actual or not coef:break
    for r in range(1,B,2):
        n,m=B+r,2*B-r
        x,y=n,m;a=0
        for k in range(1,L+1):
            b=x%2
            assert b==y%2
            a+=b
            x=(3*x+1)//2 if b else x//2
            y=(3*y-1)//2 if b else y//2
            if 3**a<=2**k:break
        else:
            pairs+=1;assert x+y==3**(a+1)
            p=(3*x+1)//2 if x%2 else x//2
            q=(3*y-1)//2 if y%2 else y//2
            s,t=p>=n,q>=m
            assert s+t==1+(3**a>2**(L+1))
            p2=(3*p+1)//2 if p%2 else p//2
            q2=(3*q-1)//2 if q%2 else q//2
            E,O,cO=(y,x,1) if x%2 else (x,y,-1)
            if 3**a>2**(L+2):expect=2
            elif 3**a>2**(L+1):expect=1+(E//2)%2
            elif 3**(a+1)>2**(L+2):expect=1
            else:expect=((3*O+cO)//2)%2
            assert (s and p2>=n)+(t and q2>=m)==expect
assert (checks,bad,pairs)==(3238109,0,16733)
```

## 6. Archive connections

Atlas origin: [signed odd-table overlap and return quotient spectrum](https://github.com/eliottcassidy2000/abstract-structures/blob/856e86eb0c6ddfd7bbe3dc5c7eefceb8f86a1377/abstract-concepts/collatz-signed-table-overlap-and-return-quotient-spectrum.md). This adds a same-word transport of actual complementary seeds rather than comparing different cylinders' abstract quotient distributions.

Three distinct archive draws:
- [September guarded sibling decoder audit](https://github.com/eliottcassidy2000/math/commit/b8aeb21630daef72310811e34423e2f0ead3c7a5): the smallest sibling does not always preserve the useful proof choice. Here the two signed siblings carry opposite next bits, so retain both.
- [September sign-strategy and landing multiplicity wave](https://github.com/eliottcassidy2000/math/commit/06bd3b79e327668cf0454fc570c40f8d32c5ca8d): named signed strategy and landing counts are different invariants. Here the reflection gives an exact algebraic seam between both signs, without equating their individual survivor counts.
- [September crossing/rotation and ballot poset clock](https://github.com/eliottcassidy2000/math/commit/c647f499b57cd2f7aab98916c2c28bee7faec24e): the real place and residue clock must be jointly retained; the new post-shell mod-4 test demonstrates that an extra bit is genuinely required.

Next obligation: analyze the actual mod-4 bit across the near-wall survivor class and the actual same-shell higher suffix distribution. The full companion bank gives a precisely marked comparison rather than pretending it governs a single positive orbit. Neither first coefficient crossing nor Zero-Regiment first surplus is proved to occur.
