# Every repunit cube is rigid, including arbitrary spacing

This resolves the carry question in the [signed-filter energy theorem](https://github.com/eliottcassidy2000/math/commit/44bc59aad31deac0f18197aeb0225a148aec1275) for a different infinite family. Repunit squares can have positive entropy ([five and ten marks](https://github.com/eliottcassidy2000/math/commit/825af716242d51494bbe5121cd9d9e68fa97c2b6)); their cubes never do.

**Theorem.** For every r≥2 and h≥1, let M=Σ_{j=0}^{r−1}10^(jh). If x and M³x both eventually have decimal digits exclusively 6 or 7, then x is rational. More generally, in base B and for any adjacent pair of digits, the same holds for M^k with k≥3 and 2^k<B−1. No restriction on length r or spacing h.

## Exact carry annihilation

After shifting both tails by the same sufficiently large power of B, their fractional parts are a/(B−1)+Σu_i B^(−i) and a/(B−1)+Σv_i B^(−i), with binary u,v. Put P(z)=1+z^h+...+z^((r−1)h), Q(z)=(1−z^h)^k, D=P(S)^k u−v; S is the forward shift. The decimal value of D differs from -(M^k−1)a/(B−1) by an integer, since omitted initial digits under shifts are integers.

Q(B) is divisible by B−1. Therefore the decimal value of Q(S)D is an integer. But QP^k=(1−z^(rh))^k, so
    Q(S)D=(1−S^(rh))^k u−(1−S^h)^k v.
Each binomial-difference filter on binary inputs lies in [−2^(k−1),2^(k−1)], so their discrepancy has magnitude ≤2^k<B−1. Its fractional decimal sum has absolute value <1 and hence is zero. A first nonzero coefficient cannot be cancelled by the remaining coefficients, since the tail relative to it has absolute value ≤2^k/(B−1)<1. Thus Q(S)D=0 exactly, with **no hypothesis about the raw coefficient mass r^k**.

D is bounded. On each residue class mod h it has kth finite difference zero, so it is a polynomial sequence of degree ≤k−1, necessarily constant. Consequently, on each lane the positive integer stencil R_r(z)^k maps input bits into a single two-adjacent-integer band {D,D+1}.

## One-step lookahead kills all branching at power three

Here is a general binary-stencil observation. Suppose the last coefficient of a finite stencil is 1, and its penultimate coefficient has absolute value ≥3. In a fixed band of width one, a finite past of length equal to the stencil degree has at most one next bit that can be continued for one further step: if two continuations first differ at the next bit, their following output values differ by the penultimate coefficient plus the difference of one further binary bit. Absolute difference at least 2 contradicts the width-one band. Therefore any infinite admissible tape evolves deterministically on finitely many states, hence is eventually periodic.

For R_r^k the last coefficients are precisely 1,k (r≥2). This proves the theorem on each lane independently, irrespective of the adjacent carry profile. A crude uniform bound is that each lane period is ≤2^(k(r−1)); the full period is h times a common multiple of the lane periods. The exact finite-state bound can be much smaller.

For k=2 the same annihilation applies but the penultimate coefficient is 2: the competing next bit may cancel exactly one unit, so the two continuations can both survive. This is the mathematical reason that the repunit-square renewals at five and ten marks do not contradict cube rigidity. It also explains why no nonnegative energy proof should exclude every square renewal.

## Exact carry transfer count for cubes (and squares without cyclic branching)

In decimal with a=6, H=r^k and rem=6(H−1) mod9. An integer carry e ranges from ceil((rem−1)/9) to floor((rem+H)/9). A phase step e→f imposes the band D=10e−f−rem. Indeed, for each suffix the weighted sum of raw-output difference plus rem is an integer and the suffix recurrence gives this equation; because D is h-periodic the carry is h-periodic too. Conversely a closed carry phase cycle and compatible lane tapes telescope to a genuine decimal equality.

For each band D let N_D be the number of marked periodic binary states in the finite order-k(r−1) graph with edge permitted exactly when the weighted window is D or D+1. At k≥3 its cyclic components are disjoint simple cycles by the two-step argument. A state in a cycle determines one marked infinite periodic lane tape. The matrix A[e,f]=N_(10e−f−rem) therefore counts all marked purely periodic tapes with the given spacing h by tr(A^h). This includes all compatible mixed carry phases, not only the constant carry. The carry sequence is unique, as a bounded solution of the carry recurrence.

Computed values for cubed repunits, h=1,2,3:
| r | h=1 | h=2 | h=3 |
|---:|---:|---:|---:|
|2|2|4|8|
|3|4|16|64|
|4|2|194|2|
|5|14|164|2474|
|6|35|1225|74735|
|7|90|10266|838932|

The r=4 example is a conspicuous spacing transition in *counts*, not in rationality: spacing two permits 194 periodic tapes even though spacing one and three each permit only 2.

For reproducibility this simple Python pseudocode constructs each N_D (the theorem means only cyclic states need be counted; no branching SCC can occur):
```python
from itertools import product
from collections import deque
def lane_counts(r,k):
    p=[1]
    for _ in range(k):
        pp=[0]*(len(p)+r-1)
        for i,a in enumerate(p):
            for j in range(r): pp[i+j]+=a
        p=pp
    d=len(p)-1; H=r**k; rem=6*(H-1)%9
    lo=(rem-1+8)//9; hi=(rem+H)//9
    counts={}
    for D in set(10*e-f-rem for e in range(lo,hi+1) for f in range(lo,hi+1)):
        if not -1<=D<=H: continue
        n=1<<d; adj=[[] for _ in range(n)]; rev=[[] for _ in range(n)]
        for s in range(n):
            w=sum(p[j]*((s>>j)&1) for j in range(d))
            for b in (0,1):
                if D<=w+b<=D+1:
                    t=(s>>1)|(b<<(d-1))
                    adj[s].append(t); rev[t].append(s)
        indeg=list(map(len,rev)); outdeg=list(map(len,adj))
        dead=[not indeg[s] or not outdeg[s] for s in range(n)]
        q=deque(s for s in range(n) if dead[s])
        while q:
            s=q.popleft()
            for t in adj[s]:
                if not dead[t]:
                    indeg[t]-=1
                    if not indeg[t]: dead[t]=True; q.append(t)
            for t in rev[s]:
                if not dead[t]:
                    outdeg[t]-=1
                    if not outdeg[t]: dead[t]=True; q.append(t)
        assert all(dead[s] or indeg[s]==outdeg[s]==1 for s in range(n))
        counts[D]=n-sum(dead)
    return [[counts.get(10*e-f-rem,0) for f in range(lo,hi+1)] for e in range(lo,hi+1)]
```

## Connections
- [Penultimate Gilbreath Gray mark](https://github.com/eliottcassidy2000/math/commit/89ace9b8a021f23aa4969ddf288d4bebcadddf7c): the penultimate register is the decisive named coefficient, not the total weight.
- [Simultaneous Collatz chord/parent squares at the penultimate cooling site](https://github.com/eliottcassidy2000/math/commit/85fc9d34424861fd0ed36af25eea8ceac54fde9b): two future compatibility checks can exclude a candidate that alone survives the first read.
- [Gilbreath penultimate boundary parity blocks](https://github.com/eliottcassidy2000/math/commit/eb670e5567f0fd0e2d381217fc952bcc490b0f28): retain separate residue lanes under a global overlap condition.

The result is unconditional for arbitrary reals and implies that π and M³π cannot BOTH have eventual 6/7 tails for every spaced repunit M. It does not establish that π itself has infinitely many other digits.
