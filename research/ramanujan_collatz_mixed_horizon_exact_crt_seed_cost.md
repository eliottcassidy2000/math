# Exact same-seed cost for many Collatz table horizons after one odd jump

The [adjacent all-halving example](https://github.com/eliottcassidy2000/math/blob/3e7aede032bb67e2e7f61afec02dbee8b5da0627/research/collatz-large-endpoint-quotients-repel-on-one-seed.md) costs an extra dyadic factor beyond the odd LCM. The same cost is exact for arbitrarily many **fixed offsets**, and survives an actual odd jump with either sign. These are special ordered words on one seed, not arbitrary late horizons.

Fix p≥0 and offsets 0=d₁<d₂<⋯<dᵣ=d (allow r=1,d=0). On the sign-s rail prescribe E^p O E^(t+d), where E is a raw halving and O is a raw odd move. Ask for the largest possible common quotient of the initial table and the table after E^p O E^(t+d_i), at all r horizons. Write
```
X=2^(t+p),   Q=2^(d+2),    D=4*2^p−3,
N_i=X*2^d_i+D,   L=lcm_i(N_i),   G=product_i(N_i)/L,
S=sum_i 2^d_i,   A=3 D^r,   C=−s G D.
```
For X≥Q and X>G D the **least** positive starting table size is
```
m_min = L(C+X B)/A,
B = the least positive residue defined by
B ≡ s G S (mod Q),    B ≡ −C X^(-1) (mod A).
```
In particular for fixed p and offsets, the exact exponential order is 2^((r+1)t), whereas the odd LCM alone is only of order 2^(rt). The factor persists even when the marked quotients are not pairwise coprime.

## Ordered CRT calculation

Here the chart is m=4n+s. After p halvings, the odd jump, and j more halvings, the table m_j satisfies
```
2^(p+j) m_j = 3m + s(2^(p+j)+D).
```
Thus its maximal quotient with m is N_i at j=t+d_i, and simultaneous maximality says exactly L|m. Moreover E^p O E^(t+d) is equivalent to 3m+sD≡0 modulo XQ. Indeed the left side is 4(3n+s2^p); the congruence forces n/2^p to be odd and the ensuing odd output to be divisible by 2^(t+d). This is a dyadic condition on the actual ordered word.

Write m=La. Since X² vanishes modulo XQ, multiplication and inversion of the product P=∏N_i give
```
P ≡ D^r + X D^(r−1) S (mod XQ),
A a ≡ −s G D + s G X S (mod XQ).
```
The second line follows by multiplying 3La≡−sD by G and multiplying by the inverse of P, then clearing D^r. All of A,G,D are odd. Thus a=(C+XB)/A, where B satisfies the displayed CRT conditions; B is odd since S is odd. For X>G D, the least positive CRT lift B gives a>0 and the preceding lift gives a<0. This also checks minimality among positive heights, not only among residues. If the halving run must stop exactly at t+d, replace Q by 2Q and add G D^r Q to the first congruence for B modulo 2Q. This comes from right side XQ in the strengthened congruence for 3m+sD and leaves the exponential order unchanged.

## Why the odd cancellation is bounded and periodic

For i<j, gcd(N_i,N_j)=gcd(N_i,2^(d_j−d_i)−1): subtract a doubled earlier label and use that N_i is coprime to D. So each shared-prime depth is governed by a fixed odd modulus. The aggregate G is bounded by the product of pairwise gcds and is periodic in t with period dividing the LCM of the nonzero offset differences. To see that pairwise data determine G, at any prime count, layer by layer, the number of labels carrying that layer minus one when the layer is nonempty; this is the valuation of G. A layer present in exactly one label contributes zero, and layers present in two or more are visible in the pairwise gcds. This echoes the [archived primewise content/primitive reduction dictionary](https://github.com/eliottcassidy2000/math/blob/ff21109996514960bedab4199ce69fdfea3a2408/01-canon/theorems/THM-3336-primitive-gaussian-multiplication-content-curved-farey-triangulation.md), without identifying Gaussian composition with Collatz.

For p=0 and offsets 0,1 at t=3, the target moduli are 9 and 17. The least heights on the plus and minus rails are respectively 1,109 and 1,339 (tables 4,437 and 5,355); the earlier pure-halving pair is 656 and 1,024. In the pure-halving chart for arbitrary offsets put X=2^t, N_i=X2^d_i−1 and D-free coefficient C=s(−1)^r G. Then the same product expansion gives m_min=L(C+XB), with B the least positive residue C S mod Q, under X>G and X≥Q. It too costs one additional t bits.

Replay: 1414 exact mixed-word cases over both rails, comparing the formula to the full modular inverse and checking every demanded quotient directly. The special size conditions can always be met for fixed p and offsets by increasing t.
