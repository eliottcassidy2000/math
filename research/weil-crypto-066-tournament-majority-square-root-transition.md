# Square-root transition in dense tournament block optimization
Session 066. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000066-pke-from-number-partitioning/README.md) only; independent pure mathematics. Continues [general dense majority theorem](https://github.com/eliottcassidy2000/math/commit/266b41b63fc96e01282e827cb972cae10ce36223) and [triple-sector optimum](https://github.com/eliottcassidy2000/math/commit/0a92efb0081b6f3b1ce511ee21c2c027bdfd079f).

Let k odd-positive half-blocks sum to m with global gcd1. Optimize G=Σ_{i<j}gcd(a_i,a_j), as in the ordinary self-converse Burnside sector. Then:

1. For any fixed eta>0, uniformly for 5≤k≤m^(1/2−eta), m≡k mod2, all sufficiently large m have a unique optimizer with k−1 equal entries. Those entries equal the largest odd integer coprime to m under (m−1)/(k−1).
2. The growth exponent 1/2 is sharp: infinitely many explicit primitive counterfamilies to the majority profile occur at k∼sqrt(m).
3. In the opposite sparse regime m/3<k≤m, the unique optimizer is the profile of triples and singletons from 062 (and it is primitive because there is at least one singleton). Thus the two mechanisms occupy genuinely separated ranges.

## Uniform dense proof
By 065 any profile with no k−1-fold repeat satisfies G≤[(k−2)/2−delta_k]m, where delta_k≥1/22 for all k≥5. For a majority profile write a for the repeated part, b=m−(k−1)a; choose greatest admissible a so G=(k−2)(m−b)/2+k−1. The elementary wheel bound T=(omega(2m)+1)2^omega(2m)+1 is m^o(1) uniformly in m. Then b≤(k−1)T, including growing k as long as the interval starts positive, ensured here. The loss of majority from (k−2)m/2 is at most k²T/2=o(m) at k≤m^(1/2−eta). Consequently it strictly beats the universal nonmajority bound for all large m, uniformly in that range.

For m prime, the greatest positive odd a below (m−1)/(k−1) is automatically coprime, so b≤2(k−1). The same comparison proves majority for k≤(1/sqrt(6)−epsilon)sqrt(m) as m→∞ (k≥5, matching parity); for bounded k use the original uniform estimate. This constant is a sufficient range, not asserted sharp.

## Explicit obstruction at square-root scale
Take any even k≥8 not divisible by3, put A=k−3, b=2k−3, m=(k−1)A+b=k(k−2). Then m even and A,b odd. gcd(A,b)=gcd(k−3,3)=1. Also 0<b<2(k−1), so A is the largest eligible odd block under (m−1)/(k−1). The optimal majority candidate is therefore
M=(A repeated k−1 times, b), score C(k−1,2)A+(k−1).
But the explicit primitive rival
R=(A+2 repeated k−2 times, 1,A)
has the same sum (since its two outsiders sum A+1), all odd, and gcd1. The two outsider pairs with a repeated entry have gcd1 because gcd(A,A+2)=1; their own gcd is1. Consequently
G(R)=C(k−2,2)(A+2)+2(k−2)+1,
G(R)−G(M)=(k−2)(k−2−A)=k−2>0.
Thus no majority profile maximizes this sector. k/sqrt(m)=sqrt(k/(k−2))→1; no extension of the uniform dense theorem to all k of exponent greater than 1/2 is possible. This uses a concrete profile collision, not a conjectural failure of prime gaps.

A parallel odd-k family takes A=k−4, b=2k−3, m=k²−3k+1 for odd k≥7 with k not congruent4 mod5, and the same rival; the score gain is 2(k−2). Both show that the square-root barrier is a real capacity collision, not simply an artifact of the wheel estimate.

## Archive threads
[Prime choice for three blocks](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206), [four-block residue cutoff](https://github.com/eliottcassidy2000/math/commit/b679d5ad3ef68bc5c75015bdfdadf7584a44a943), [fixed-defect triple profile](https://github.com/eliottcassidy2000/math/commit/0a92efb0081b6f3b1ce511ee21c2c027bdfd079f). The two rival shapes are an actual (k−1)+1 versus (k−2)+1+1 transition; the square-root boundary recalls the peers' Andrica and cubic-collar capacity work, while the proof here is purely finite gcd arithmetic. It neither proves a uniform all-k transition constant nor a result about prime-gap coverage.
