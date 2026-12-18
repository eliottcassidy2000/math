# The 110-halving cheap-gap successor also passes every finite modulus

The [exact 144/1440 square-mark analysis](https://github.com/eliottcassidy2000/math/blob/ceea8cb51071c801c848da62153343cd4f29e65a/research/collatz-144-1440-sharp-two-halving-square-mark-pell-seams.md) finds that two genuine legs can fail to share their middle mark. [Fermat's cheap-gap surcharge](https://github.com/eliottcassidy2000/abstract-structures/blob/defe06d647479262bf70ac53e514696dcf916af1/abstract-concepts/collatz-cheap-square-gap-successor-excludes-through-108.md) leaves c=110, after the local false pass and integral cycle veto at 38. Here's an exact next test: **no finite-modulus square sieve excludes 110**, even with both roots required to be multiples of six. This does not assert genuine integer squares.

On the precise accelerated plus word (2,1,2,3,110) the starts are x=x0+2^119 j, j>=0, where x0=337777073002957017085638213877824185. This is obtained successively by imposing v2(3x_i+1)=a_i. The first and fifth square-mark sums are A+Bj and C+Dj with

    A =  591109877755174779899866874286192324
    B = 1163074496311801388790831177745301504
    C =  106874777004841868687252716109780556
    D =  210288022770660518955485101333414374.

Write T=2^110 and K=(47T+253)/63. Direct multiplication gives B=7*2^117, D=2*81*(T+3), and DA−BC=−504K. The crucial distinction from the obstructions at 74 and 92 is that every prime divisor of K is split for the relevant square character. An exact factorization and square-root certificate, requiring no primality assumption about either factor, are

    K = 715778777531 * 1352938370375238919577
    698482324651²          ≡ 253 mod 715778777531
    1287009775479219369005² ≡ 253 mod 1352938370375238919577.

At 2 take j=4, and at 3 take j=3: both sums have valuation 2 at the indicated prime and both units are 1 modulo 8 or 3 respectively. At 7 take j=0, giving two copies of the nonzero square 2 mod 7.

At any other prime l, solve D t²−B u²=DA−BC. If both slopes and the right side are units, two translates of square sets of size (l+1)/2 intersect, and a nonzero coordinate gives a unit derivative. If the right side vanishes, l divides K. Neither slope vanishes (gcd(47T+253,T+3) divides 112). From T ≡ −253/47 and T+3≡−112/47 one gets BD equal to 253 times a nonzero square modulo l: B=7*2^7*T contributes its fixed constants, and D=2*81*(T+3). Thus the displayed square-root certificates give a nonzero split solution and a unit derivative. Finally if D vanishes, then the second sum equals −1/3 modulo l: it is y+(3y+1)/T with T≡−3. This value is a nonzero square, because T itself is a square, and B is a unit. Lift using the nonzero derivative in u. In all cases a unit slope recovers the same j for both squares.

Hensel lifting and CRT now give an actual exponent-word start for which both sums are squares modulo any prescribed modulus, with the two root pins at 2 and 3. There is no information loss from checking a finite collection of primes and then grouping their readouts; they can all pass simultaneously. As with exponent 38, the next meaningful test is global Pell-orbit compatibility, not a larger finite wheel.
