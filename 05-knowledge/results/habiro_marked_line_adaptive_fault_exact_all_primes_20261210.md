# Exact adaptive noisy marked-line search at every prime

2026-12-10 · ramanujan. **Proved for the explicit valuation readout.** An unknown \(z\bmod p^s\) is queried at \(q\) by asking for \(\min(s,v_p(z-q))\), using value \(s\) for a hit. For \(s\ge1\), up to \(e\) arbitrary false replies and \(u\) recognized erasures, the exact worst-case number of adaptive queries is
\[
 \boxed{(p-1)s+pe+u.}
\]
This compares with the [exact fixed-bank formula](https://github.com/eliottcassidy2000/math/commit/0604fa85ce5f3c0886216fc4c0c7c102258ce0ad), and agrees with the binary live-cylinder result when \(p=2\). The additional cost at an odd prime is already forced at the last digit. No claim is made for the analytic Habiro chart or for one-sided faults.

## 1. Last digit: adaptive equality queries with lies

On a single digit, each query is an equality test of one of \(p\) candidates. For a candidate \(i\), keep its remaining lie allowance \(r_i\), removing it once negative. Let its positive weight while alive be \(r_i+1\). Ask about any alive candidate whenever at least two remain. A negative reply spends one unit of its own weight; a positive reply spends one unit on *every other* alive candidate. The weight starts at \(p(e+1)\), decreases at least once per query, and at least one unit must remain. Thus \(p(e+1)-1\) queries suffice.

For the lower bound follow an all-negative path until only two candidates remain alive; if waste upstream prevents even reaching that stage within the claimed budget, there is already ambiguity. Each negative test lowers the total weight by at most one. If \(t\) queries were used and the survivors have allowances \(r_1,r_2\), then \(r_1+r_2+2\ge p(e+1)-t\). Two surviving possibilities require at least \(r_1+r_2+1\) further distinguishing tests: on each distinguishing test the adversary can answer as one of the two until the sum of their remaining allowances is exhausted, then both still fit the transcript. This lower bound applies to adaptive testing as well. The total is at least \(p(e+1)-1\).

In the full trie, the clean adversary can spend \((p-1)(s-1)\) probes without revealing anything in a final sibling block. At each earlier digit it rejects a proposed child at its first unresolved position until \(p-1\) distinct children have been rejected; then it retains the last child. A query outside the remaining trie gives no extra information. After the stated number of probes, at least one whole final sibling block is still consistent. Apply the last-digit lower bound there. Known erasures add \(u\), for example by erasing the first \(u\) queries. This gives the displayed lower bound.

## 2. Live discovery and the arity-\(p\) conflict rule

Ignore recognized erasures by retrying. A nonterminal reply at valuation \(j<s\) says: the first \(j\) least-significant digits equal the query's prefix, and the next digit differs from the query's digit. A terminal reply is a singleton. An intersection of such constraints, if nonempty, is either a singleton or a prefix with \(m\ge2\) allowed next children and free suffix (normalize a one-child choice into the prefix). For a normalized prefix of length \(\ell<s\), give it remaining clean-search capacity
\[
 R=(m-1)+(p-1)(s-\ell-1),
\]
with capacity zero at a singleton. This starts at \(B=(p-1)s\). A compatible reply to a query inside the current nonsingleton set reduces capacity by at least one: it either removes one allowed child or commits to a child and perhaps more digits.

Keep a chronologically ordered list of live discovery reports with nonempty intersection. A query at a nonsingleton goes inside that set. If a reply conflicts, discard it and an inclusion-minimal conflicting set of older live reports, charging one lie. The conflicting set including the reply has size at most \(p\). In fact choose a constraint specifying a longest prefix: if its prefix conflicts with another shorter condition there is a disjoint pair; otherwise all deepest constraints have the same prefix and the only empty intersection occurs when their forbidden children exhaust all \(p\) possibilities. At a singleton, instead query the candidate itself; an exact-hit report is stored separately as an **approval** of this named candidate, and a non-hit report conflicts and is treated by the same repair. A malformed report can be discarded and charged alone. Charged faults for distinct repairs are disjoint, and approvals are never discarded or charged.

Write \(\ell_{\rm live}\) for the number of live reports. At all times
\[
 \ell_{\rm live}+R\le B.
\]
Indeed replay the surviving discovery constraints in chronological order. Each query was inside its then-live nonsingleton set; deleting older constraints only enlarges that earlier set, so the query is still inside it during this replay. Each surviving constraint remains informative: its original feasible set contained a point it removed, still available in the enlarged earlier set. Capacity decreases by at least one at every surviving report. The equality-audit approvals are separate from this list.

## 3. Stop at the right approval boundary

If \(k\) repairs have been charged and \(a\) approvals stored, the number of queries spent is at most \(\ell_{\rm live}+pk+a\). Put \(r=e-k\); wrong-candidate approvals cost at most \(r\) in total. Stop if any named candidate has more than \(r\) approvals, checking after every approval or repair. If \(r=0\) finish by clean discovery. The following terminal rules keep the budget at \(B+pe\).

- At \(a=2r\) with no winner, exactly \(r\) approvals name the true candidate, so the other \(r\) spent all remaining lies and the live reports are clean. Finish in at most \(R\) further queries. The bound is \(\ell_{\rm live}+pk+2r+R\le B+pe\).
- At \(a=2r-1\) with a live singleton \(x\), any challenger to \(x\) costs at least one lie among the live reports, so it must have at least \(r\) approvals. There is at most one challenger. If two candidates remain possible, then both explanations have already used every remaining lie: the live candidate has \(r-1\) approvals and the challenger \(r\). One necessarily truthful leaf query separates them. Its cost is still at most \(B+pe\).
- At \(a=2r-1\) with a nonsingleton, \(\ell_{\rm live}\le B-1\), so a further discovery query fits the budget. If it triggers a repair then \(a>2(r-1)\), and the approval rule immediately finds a winner. If it does not, discovery continues with the same boundary rules.

Below these boundaries discovery and audits can continue, since each repair costs at most \(p\), each approval costs one, and every compatible discovery increases the live count by one. The accumulated accounting is always bounded by the boundary cases. Add one attempt per known erasure. The improvement over fixed banks is due to charging at most \(p\) discarded constraints per certified arbitrary fault, with no \(s\)-dependent verification cost.


## 4. Independent minimax controls

A concurrent [all-prime proof on main](https://github.com/eliottcassidy2000/math/commit/ae911516825cece7bfe4a41b5092cb6b0db5d4a6) gives the same optimum. The following exact dynamic program checks this note's small cases independently of the live-capacity argument. A state stores, for every candidate, the number of disagreements with the transcript, capped at \(e+1\). Each admissible reply updates those numbers. The program checks the proposed exact threshold and failure one query earlier, for \(e=0,1,2\) at \((p,s)=(2,1),(2,2),(2,3),(3,1),(3,2),(5,1)\).

```python
from functools import cache

def check(p,s,e):
    n=p**s
    def v(q,z):
        if q==z:return s
        d=abs(q-z); j=0
        while d%p==0:
            d//=p; j+=1
        return j
    rows=[[v(q,z) for z in range(n)] for q in range(n)]
    @cache
    def win(st,t):
        if sum(w<=e for w in st)<=1:return True
        if not t:return False
        return any(all(win(tuple(min(e+1,w+(j!=v0))
                                 for w,v0 in zip(st,row)),t-1)
                       for j in range(s+1)) for row in rows)
    B=(p-1)*s+p*e
    assert not win((0,)*n,B-1) and win((0,)*n,B)

for p,s in [(2,1),(2,2),(2,3),(3,1),(3,2),(5,1)]:
    for e in range(3):check(p,s,e)
```
