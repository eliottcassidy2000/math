# A general feedback bound for the four-coordinate terminal register

The [exact two-lie decoder](https://github.com/eliottcassidy2000/math/blob/e82969c8cfed57cf78fb8dd4bdf6bdc6c9ce10de/research/hadamard-chan-pak-terminal-two-lie-eight-adaptive.md) uses eight adaptive reads. For arbitrary t≥3 independently wrong integer reports, a fixed sufficiently large width admits a read-once adaptive decoder with at most **3t+3** reads. This improves the [sharp fixed budget](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) of 4t+2. The adaptive lower bound 2t+4 remains; this is not an optimality claim. With s flagged erasures the upper bound becomes 3t+3+s at a sufficient width.

Read F(B)=aQ(B)+b floor(B/2)+c_(B mod2). Start with t+2 unerased probes of each parity, chosen from the one-mark strictly concave family of the fixed-budget proof. No three points in one parity are collinear, so distinct slopes (a,b) allow at most two agreements per parity. Enumerate the integral candidates fitting at least t+4 initial reports. This is a finite list: any such candidate fits at least two points of each parity and at least three in one, so it is determined by three noncollinear reports there and one in the other parity.

## If candidate slopes differ

Any two candidates of different slopes share at most four fitted reports. Since there are 2t+4 initial answers, each must fit exactly t+4, spending all t lies. Every other candidate also has different slopes from at least one of those two, so all candidates have spent all lies. Make one fresh generic query per parity, separating all distinct triples (a,b,c_e). Together the two answers determine the register. Such a query exists in any sufficiently long one-mark family: a pair of distinct triples excludes at most two probes by strict concavity, and the list size is bounded by the number of four-subsets of the initial 2t+4 probes. This branch costs at most 2t+6 reads.

## If all candidate slopes agree

Subtract the common slope contribution. For each parity e, the initial adjusted replies are t+2 reports of its constant. Write m_e for the least mismatch count in that parity and n_e for the second-smallest mismatch count over different constant values. Then m_e+n_e≥t+2, because the agreements of two different constants are disjoint.

If both constants could vary among viable candidates, we would have n_0+m_1≤t and n_1+m_0≤t. The preceding inequalities would force both m_0≥m_1+2 and m_1≥m_0+2, impossible. Thus one parity is already fixed. Let its actual mismatch count be u. On the other parity the remaining total lie allowance, including the initial replies there, is t−u. Ask fresh probes of that parity until its total is 2(t−u)+1, or return immediately if it is already unique. After subtracting the common slope, majority gives the exact constant. The number of extra reports is at most max(0,t−1−2u)≤t−1.

The larger branch cost is 2t+4+max(2,t−1)=3t+3 for t≥3. For flagged erasures choose a fresh query of the needed kind whenever erased, maintaining the strict-concavity panel and allowing enough unused probes. Each erasure costs one extra read and changes no lie allowance. This decodes the full integer register; it does not assume every signature is realized by a tournament or imply odd-value coverage.
