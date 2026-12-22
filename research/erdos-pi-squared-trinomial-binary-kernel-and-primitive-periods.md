# Exact binary kernel and primitive periods for the squared signed-trinomial clock

Status: proved classification and count, with 737,190 exact finite replay cases. This is a local multiplier theorem, not a proof of the restricted-digit question for pi.

The starting point is the [integer-energy theorem for signed trinomials](https://github.com/eliottcassidy2000/math/commit/44bc59aad31deac0f18197aeb0225a148aec1275): if x and (10^b-10^a+1)^2 x eventually use only 6 and 7, 0<a<b, then the late binary recoding is periodic and satisfies

    (1-S^a)(1-S^(b-a))(1+S^b) u = 0.

Conversely a periodic binary solution gives a tail preserved by every power of the multiplier. The original period bound is lcm(a,b-a,2b). Here we classify all the binary solutions, not just the linear Fourier space.

## The three mutually exclusive mechanisms up to overlaps

Let g=gcd(a,b), A=a/g, D=(b-a)/g, B=b/g=A+D. On each of the g residue lanes modulo g, the reduced shifts A,D,B are pairwise coprime. We claim that on EACH lane independently every periodic binary solution belongs to one of exactly three families:

1. arbitrary A-periodic binary word;
2. arbitrary D-periodic binary word;
3. arbitrary B-antiperiodic binary word, i.e. u(i+B)=1-u(i).

In particular for g=1 the maximum possible least period is exactly 2b, attained by the word 0^b 1^b. The previous lcm bound can be cubic in b; no mixing of all three frequencies is possible within one binary lane.

Proof: work on the cyclic group of length L=lcm(A,D,2B). By finite Fourier decomposition, write u(i)=f(i mod A)+h(i mod D)+k(i mod 2B), where k(i+B)=-k(i). The functions may be real: assign each allowed complex-conjugate frequency pair to one of the three factors containing it. Each factor's root set is invariant under conjugation. Repeated roots cause no Jordan blocks on a finite cycle.

Use the elementary rectangle lemma: if f(x)+h(y) takes values only in {0,1} for all pairs x,y, then at least one summand is constant. Otherwise each has two distinct values, and their independent sum has at least three distinct values.

If A,D are both odd, B is even and gcd(AD,2B)=1. CRT lets i mod AD and i mod 2B vary independently. The rectangle lemma says either k is constant (then zero by antiperiodicity), or f+h is constant. In the first case another CRT, since gcd(A,D)=1, gives an A- or D-periodic word. In the second case u is 2B-periodic and u(i)+u(i+B) is independent of i. Nonconstant binary u forces the constant to be 1; constants are already in the first two families.

If one of A,D is even, B is odd and gcd(AD,2B)=2. CRT allows all combinations separately within each parity. If k is nonconstant on either parity, it is nonconstant on both because shift B exchanges parities and negates k. Hence f+h must be constant on each parity. Now u depends only on i mod 2B and the sum u(i)+u(i+B) is constant, equal to 1 unless u is constant. If k is constant within each parity, it is a two-periodic function and can be absorbed into the even-period summand. Apply CRT to the remaining A- and D-periodic functions. This exhausts all possibilities.

Conversely each of the three families is binary and solves the factored recurrence. More concretely T=1-S^A+S^B acts as S^B on the first family, as the identity on the second, and as 1-S^A on the third; these preserve the stated families. Thus all nonnegative multiplier powers preserve their digit restriction. Different lanes are independent.

## Counts including arbitrary named periods

On the full L-cycle the three family sizes per lane are 2^A, 2^D, 2^B. The first two intersect in the two constants. The third has no constant and intersects the even-period family, when present, in exactly the two alternating words. Indeed gcd(B,A)=gcd(B,D)=1, so a B-antiperiodic A- or D-periodic word must alternate along a generator, and B is odd when A or D is even.

Consequently the full marked period-gL count is

    (2^A + 2^D + 2^B - 2 - 2*[B odd])^g.

No quotient by rotations is taken. For a=g,b=2g this is exactly 6^g, the previously known four-phase case. For (a,b)=(1,3), the full count is 10, not 2^lcm(1,2,6); for (2,5) it is 40; for (3,7) it is 148. In every coprime case the only possible least periods are divisors of A,D, or 2B.

More generally fix any positive integer q, not necessarily a divisor of gL. Set h=gcd(g,q), n=q/h, and

    x=gcd(A,n), y=gcd(D,n), z=gcd(B,n).
    C(n) = 2^x + 2^y - 2
           + [n/z even]*(2^z - 2*[x even] - 2*[y even]).
    F(q) = C(n)^h.

There are exactly F(q) marked q-periodic binary words satisfying the squared multiplier test. To see this, on Z/q the shift by g has h independent cycles of length n. On each, applying the proved classification (or extending it to a common multiple of n and L) restricts the first two families to periods dividing x and y. The shift by B on Z/n has z cycles of length n/z; an antiperiodic assignment exists precisely when this length is even and has 2^z choices. Its intersections with the first or second family are the two alternating choices iff x or y is even, respectively. No triple intersection. This proves the formula.

By Möbius inversion the number of words of EXACT period q is sum_{d|q} mu(q/d) F(d), and the number of unmarked cyclic orbits is this number divided by q. This handles the lane rotation correctly, including q not divisible by g. No enumeration of a potentially huge lcm is needed.

## Independent finite replay

All 45 pairs 1<=a<b<=10 and 13 lengths q=1..13 were tested against the literal integer square filter, not the factored kernel. The following plain Python reproduces the 585 comparisons over 737,190 candidate words (the cycle orientation may be reversed without changing counts):

    from math import gcd
    for b in range(2,11):
      for a in range(1,b):
        g=gcd(a,b); A=a//g; D=(b-a)//g; B=b//g
        for q in range(1,14):
          h=gcd(g,q); n=q//h
          x,y,z=gcd(A,n),gcd(D,n),gcd(B,n)
          C=2**x+2**y-2
          if n//z%2==0: C+=2**z-2*(x%2==0)-2*(y%2==0)
          literal=0
          mask=(1<<q)-1
          def S(w,k):
            k%=q
            return ((w<<k)|(w>>(q-k)))&mask
          for w in range(1<<q):
            AA,BB,CC,DD,EE=[S(w,k) for k in (a,b,2*a,a+b,2*b)]
            if all(((w>>j)&1)-2*((AA>>j)&1)+2*((BB>>j)&1)
                   +((CC>>j)&1)-2*((DD>>j)&1)+((EE>>j)&1) in (0,1)
                   for j in range(q)):
              literal+=1
          assert literal==C**h,(a,b,q,literal,C**h)

## Three historical mechanisms

- [July S172 tournament self-loop two-periodic difference construction](https://github.com/eliottcassidy2000/math/commit/5acff0876bf52afcc8cec14956841018bba13390) is genuinely incomplete for larger metagraphs. Here the parity cut is complete precisely because the only shared CRT coordinate of AD and 2B is parity; this supplies an explicit condition to check before claiming such completeness.
- [July heptagon parity / roots of z^7=-1](https://github.com/eliottcassidy2000/math/commit/88c8274e76c36ef6ec7b1211f8b472f9f0dee7b6) separates a signed antipodal clock from its unsigned sevenfold rotation. Here the antiperiodic family realizes the negative-root clock on binary digits and its overlap with the unsigned families is just two alternating words.
- [March Cayley comparison filter](https://github.com/eliottcassidy2000/math/commit/6c5355885c7d23baaae8044fbdf31bf2da5585b9) studies transfer modes. In this theorem the exact unit-frequency modes alone are not sufficient to count states: the integer binary rectangle lemma rules out simultaneous nonconstant modes on independent CRT coordinates.

This extends the all-lag energy theorem and the five-tap observer theme: linear modes can coexist in the ambient space even when binary points must select one of three families. A pi-specific proof still needs an independent argument selecting x itself, rather than one of the pair x and M²x, as failing the alphabet restriction.
