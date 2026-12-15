# MC3: polynomial division and exact counting for antichain targets and prime-power divisor periods

This settles the case of prime-power antichain divisor supports asked about in [Bridoux–Crespelle–Phan–Richard, §6](https://arxiv.org/html/2504.11943v2#S6) when the target support is an antichain. It also allows comparable prime powers and 1 in the divisor support. The input is a binary list of periods and positive multiplicities. No factoring oracle is used. Exact counting is polynomial even in this succinct representation. For a broader recent discussion see [Kuosa §1.4](https://hexagonmath.org/pdf/2612.02103v1#page=4); we do not claim polynomial time for unrestricted targets.

## Disjoint groups

For nonempty A and B, every eligible quotient period t has lcm(a,t) in the support of B for each a in A. This is necessary since multiplicities are nonnegative and C_a C_t = gcd(a,t) C_lcm(a,t). Let its tuple list those outputs in the fixed order of A's support.

If eligible t,u share an output b via a,c, then their tuples agree and the periods are comparable:

* If a,c are powers of the same prime, t and u agree outside that prime, so they are comparable. Their outputs at each other input are also comparable, hence equal by the target antichain.
* If a,c are powers of different primes, then c divides t, since t agrees with b outside the prime of a. So t=lcm(c,t) belongs to the target and divides b, hence t=b. Likewise u=b.
* If a or c equals 1, one of t,u is b and the other divides b. Their outputs then agree as in the first case.

Therefore tuple groups have disjoint output sets, each group is totally ordered by divisibility, and if its smallest length is t₀ then its multiplicity columns satisfy V_t=(t/t₀)V_t₀. Indeed in each target coordinate b every contribution is multiplicity_A(a)·at/b. The group target must be one common nonnegative integer multiple M of the smallest column. When it is, M copies of C_t₀ construct a quotient. A missing target coordinate or inconsistent multiplier rules one out.

Enumerate eligible lengths from one input a=p^e and each target b: if a does not divide b there are none; if v_p(b)>e only t=b works; otherwise strip p^e and insert p^j (0≤j≤e). If a=1, try t=b. One extracts the prime of a promised prime power with exact integer roots and primality testing (or use the largest exponent giving an exact root). All enumeration, grouping and construction are polynomial in the bit length. If A contains two distinct prime bases or 1, all groups are singletons. In a nonsingleton group the periods can vary at only one prime by the enumeration, and a port with a different prime or 1 would retain that variation instead of yielding equal outputs.

## Counting in binary time

For each group insert the chain of ratios 1=w₀ | w₁ | … | w_d with successive integral ratios b_i=w_i/w_(i−1). The count is the number of nonnegative representations of M in those denominations, and independent group counts multiply.

For any finite chain, denote a count by F_(b₁,…,b_d)(n). Writing the number of ones by its residue modulo b₁ yields
```
F_(b₁,…,b_d)(n) = sum_{j=0}^{floor(n/b₁)} F_(b₂,…,b_d)(j),
F_empty(n)=1.
```
Do not explicitly sum over a binary-large interval. Carry a weighted sum of F_tail(j) over j=0…N, starting at N=floor(M/b₁) with weight polynomial P(j)=1. Eliminating the next ratio b replaces N by floor(N/b) and P(j) by Q(j)=S(N)−S(bj−1), where S(x) is the unique polynomial that equals sum_{i=0}^x P(i) at nonnegative integers. In the binomial basis P(x)=sum c_i binom(x,i), use S(x)=sum c_i binom(x+1,i+1). The degree rises by at most one. Reconstruct Q in the same basis by forward differences at 0,…,degree(Q); evaluate its polynomial extension even for sampled bj>N. The final weighted sum is S(N). There are d stages, polynomially many operations, and polynomial bit sizes: evaluations use arguments bounded by max(M,(d+1)·max b_i), at degree at most d+1, and each forward-difference step costs at most an additional O(d) bits. Counts themselves are bounded by (M+1)^(d+1) per group. This also works for mixed-radix chains.

Sanity checks: a preliminary scan compared decision with direct nonnegative enumeration on 31,145 small antichain targets, and the compressed counting step separately matched 8,640 short partition-DP instances (bases 2–7, heights 0–5, targets 0–239). Without the antichain hypothesis divisor C₄+C₉ gives outputs {4,9} from t=1 and {4,18} from t=2. The common output no longer identifies a whole tuple, so the separation proof cannot be used. Example within the theorem: (C₄+C₉)C₆=2C₁₂+3C₁₈.

## Connections and scope

A [marked modular frieze](https://github.com/eliottcassidy2000/abstract-structures/blob/458f52ea27d27f6e8371b9407309e825eaf98dbf/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) exposes the gcd within a single return. The antichain argument does the additional work of tying all local readings to one quotient column. The [one-eighth wedge factor recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/65f593063d12db357acec01ab71eefcaeaee368e/abstract-concepts/wedge-count-prime-recovery-and-certified-alternation.md) is an exact counting reduction on a different input, not used here. [Signed prime-edge descent](https://github.com/eliottcassidy2000/translations/blob/731725a0ed6a086089434a04f6534ffcef9bec20/absolute-shtuka/prime-edge-graphs-and-signed-necklace-descent.md) has infinite compatibility conditions absent from this positive finite problem. No general factoring algorithm, PH collapse, or absolute-shtuka construction follows.
