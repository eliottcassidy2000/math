# Odd rational stretches cannot embed the bare Rule 30 tower

Let f be an induced self-embedding of the infinite one-vertex delayed tournament. Suppose there are integers p>q>=1 and b_r, 0<=r<q, such that for all sufficiently large n,

    f(qn+r) = pn+b_r.

If gcd(q,6)=1 and either p is odd or 3 divides p, no such embedding exists. This covers every eventual integer stretch with odd slope greater than one, as well as every integer slope divisible by three, with arbitrary intercepts. It also excludes the indicated rational Beatty slopes, without a finite search on slope size. Independently, b_0<=0 is necessary for any such embedding, whether or not these gcd conditions hold. Even numerators not divisible by three and other denominators are not disposed of.

## Virtual negative rows give observable spatial periods

In this tournament i->j for i<j is the bit B_(j-1)(i) of the right-rim register. These traces are pure periodic in time at each fixed address, so the bits at negative integer times are legitimate periodic extensions. The [inverse seed analysis](euclid_rule30_inverse_period48_first_jump_20261211.md) proves that for k>=2 the least eventual spatial period of B_(-k) is P_k=3·2^m, the periods form a nondecreasing divisibility chain, and they are unbounded. The argument only uses the four-state inverse on cyclic tails and the fact that no two of these inverse tails can be cyclic shifts while both subsequently flow forward to zero. Also B_(-1) is the all-ones state.

## Read one arithmetic class, then go backward in time

For each fixed i, comparing it to the large vertices qn and comparing their images gives

    B_(qn-1)(i) = B_(pn+b_0-1)(f(i))

for all sufficiently large positive n. Both sides are periodic functions of n, so the identity holds for all integers n. Setting n=0 proves the intercept constraint: if b_0>=1, then the all-ones state would equal a finitely supported physical row on the infinite image of f.

Now put n=-k for large positive k. The two time indices are -K and -L, where K=qk+1 and L=pk+1-b_0. Further restrict i=qm+r for any one fixed r and all large m. We get the equality of eventually periodic words in m:

    B_(-K)(qm+r) = B_(-L)(pm+b_r).

A subsequence sampled with stride coprime to the original least period retains that period; in general its least period divides the original period divided by the stride-period gcd. If gcd(q,6)=1, the first word has exact period P_K, hence has an odd factor 3. If 3 divides p, the second word has a period which is a power of two, impossible. Otherwise, if p is odd both strides are coprime to their respective periods, so P_K=P_L.

Because p>q, the intervals [qk+1,pk+1-b_0] overlap for all sufficiently large k and cover a tail. The nondecreasing periods are constant on each such interval, hence eventually constant, contradicting unboundedness. This finishes the odd-numerator case without any assumption of monotonicity beyond the eventual displayed formula. The observations use the negative-time *spatial* odd factor, not the finite positive-time dyadic return alone.
