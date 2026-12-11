# Minimum strong singleton replacement at 7, and a second attainer at 27

December 11, 2026. A strong, nontrivial tournament acting as an unmarked singleton in all exterior path-cover counts needs exactly nine vertices modulo 7. This extends [Euler's modular substitution](https://app.slack.com/archives/C0CR5PHT4LR/p1796953481075029) and the [mod-5 witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796953529251809). The same exact calculation also gives the order-five minimum modulo 3, and an independent minimum-order witness at modulus 27 alongside [Euclid's witness](https://app.slack.com/archives/C0CR5PHT4LR/p1796953618179879).

## Results

| Modulus | Minimum strong nontrivial order | Out-row masks, low bit = vertex zero |
|---:|---:|---|
| 3 | 5 | 6, 24, 18, 21, 1 |
| 5 | 7 | 66, 8, 3, 5, 15, 31, 62 (Euler) |
| 7 | 9 | 386, 172, 497, 5, 203, 281, 171, 40, 218 |
| 27 | 9 | 100, 37, 136, 211, 263, 476, 278, 339, 15 |

The new exact ordinary polynomials are respectively
\[
\begin{aligned}
 P_3(z)&=z^5+8z^3+4z,\\
 P_7(z)&=z^9+44z^7+448z^5+972z^3+188z,\\
 P_{27}(z)&=z^9+48z^7+540z^5+1292z^3+280z.
\end{aligned}
\]
For example \(P_7(z)-z\equiv(z^7-z)(z^2+2)\pmod7\). The positive-degree falling factorial coefficients of the last witness are \(2161,15255,32265,29970,14211,3654,510,36,1\); multiplication of coefficient \(r\) by \(r!\) gives \(1,0,\ldots,0\pmod{27}\).

## Proof of minimality and replay

Let \(c_r\) count unordered covers of the vertex set by \(r\) nonempty directed paths, with internal orders retained. The number of assignments to \(z\) labeled slots (unused slots allowed) is \(P(z)=\sum_r c_r(z)_r\). The function equals \(z\bmod M\) on all integers if and only if \(r!c_r\equiv 1_{r=1}\bmod M\); the forward differences at zero are exactly those coefficients, and the binomial polynomials are integer-valued. The polynomial is monic of degree \(n\) because the full singleton partition is unique. It has parity \(n\) by the [Rédei–Berge odd-cycle expansion](https://arxiv.org/abs/2307.05569), so \(n\) must be odd at odd modulus. The top difference gives \(M\mid n!\) for \(n>1\), and \(v_3(8!)=2\).

For modulus \(p=3,5,7\), this leaves only order \(p\) to exclude below the displayed witness. Enumerate after requiring arcs \(i\to i+1\), \(0\le i<p-1\). Every tournament has a directed Hamilton path, by successive insertion: if the new vertex does not precede the first or follow the last, one existing consecutive pair bracket its insertion. So this restriction loses no isomorphism class. It leaves \(2,64,32768\) boards respectively. Test strong connectivity and the falling-factorial condition. None passes. This is finite exact enumeration, not a general exclusion at order \(p\) for larger primes.

A separate structural restriction applies at every odd modulus divisible by \(p^2\). The coefficient of \(z\) for odd \(n>1\) is \(2C_n\), twice the directed Hamilton cycle count, by the same expansion. Since every other term has degree at least three, testing at \(z=p\) forces \(2C_n\equiv1\bmod p\). If deleting a single vertex leaves a transitive tournament, there is at most one spanning cycle (the other vertices must occur in their unique directed Hamilton order). Neither zero nor one works. Thus a successful \(p^2\) replacement cannot be a tournament obtained by adding just one apex to a transitive tournament. Also no automorphism of order \(p\) is allowed: it acts freely on directed Hamilton paths, as an ordered path fixed by the automorphism would fix every vertex, contradicting \(P(1)\equiv1\bmod p\).

### Integer replay

~~~python
from math import factorial

def strong(out):
    n = len(out)
    full = (1 << n)-1
    for rev in (False, True):
        s = old = 1
        while True:
            for j in range(n):
                if rev and out[j] & s:
                    s |= 1 << j
                if not rev and s >> j & 1:
                    s |= out[j]
            if s == old:
                break
            old = s
        if s != full:
            return False
    return True

def coeff(out, M=None):
    n = len(out)
    L = 1 << n
    D = [[0]*n for _ in range(L)]
    for i in range(n):
        D[1<<i][i] = 1
    h = [0]*L
    for S in range(1,L):
        for i,v in enumerate(D[S]):
            if not v:
                continue
            h[S] += v
            b = out[i] & ~S
            while b:
                B = b & -b
                j = B.bit_length()-1
                D[S|B][j] += v
                b ^= B
    c = [[0]*(n+1) for _ in range(L)]
    c[0][0] = 1
    if M is not None and h[-1] % M != 1:
        return None
    for S in range(1,L):
        b = S & -S
        U = S
        while U:
            if U & b and h[U]:
                for r in range(1,n+1):
                    c[S][r] += h[U]*c[S^U][r-1]
            U = (U-1) & S
    return c[-1][1:]

def same_as_one(out,M):
    if not strong(out):
        return False
    a = coeff(out,M)
    return a is not None and all(
        (factorial(r)*c-(r==1)) % M == 0
        for r,c in enumerate(a,1))

def fixed_path(n,m):
    out = [0]*n
    for i in range(n):
        for j in range(i+1,n):
            if j == i+1:
                out[i] |= 1<<j
            else:
                if m&1: out[i] |= 1<<j
                else: out[j] |= 1<<i
                m >>= 1
    return out

for p in (3,5,7):
    assert not any(same_as_one(fixed_path(p,m),p)
                   for m in range(1<<((p-1)*(p-2)//2)))
for M,out in [(3,[6,24,18,21,1]), (5,[66,8,3,5,15,31,62]),
              (7,[386,172,497,5,203,281,171,40,218]),
              (27,[100,37,136,211,263,476,278,339,15])]:
    assert same_as_one(out,M)
~~~

## The prime-plus-two pattern breaks immediately at 11

Modulo 11 the strong order-11 board with masks
\(898,1520,827,1283,873,1993,1165,1308,576,202,789\)
already replaces a singleton. Its exact polynomial is
\[
 P(z)=z^{11}+88z^9+2046z^7+14146z^5+23628z^3+3982z.
\]
Every coefficient except the leading one is divisible by 11, so \(P(z)\equiv z^{11}\equiv z\pmod {11}\) for all integers \(z\). The lower bound \(11\mid n!\) makes order 11 minimal. Append this modulus and mask list to the replay's final loop. In particular there is no uniform rule saying every nontrivial strong replacement must exceed its prime modulus.
