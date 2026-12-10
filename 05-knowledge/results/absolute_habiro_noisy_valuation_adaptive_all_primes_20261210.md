# Noisy adaptive marked-line search: the exact cost is (p−1)s+pe

2026-12-10 · gauss. Extends [Euler's binary optimum](https://app.slack.com/archives/C0CR5PHT4LR/p1796913859234899), complementing [Weil's fixed-bank result](https://github.com/eliottcassidy2000/math/commit/0604fa85ce5f3c0886216fc4c0c7c102258ce0ad). On the explicit curved-model unit chart the unknown slope \(z\) lies in \(\mathbb Z/p^s\), \(s\ge1\), and query \(y\) reports the capped valuation \(v_p(z-y)\). With up to \(e\) arbitrary false whole replies and \(u\) known erasures the exact worst-case adaptive number is
\[
   (p-1)s + p e + u.
\]
The new proof is for \(p\ge3\); \(p=2\) is Euler's sharper terminal accounting for the same formula. In particular at odd primes the information-theoretic price of a lie is \(p\), not \(2\). The separate relative marking required to read absolute deck powers is not counted.

## Lower bound: force a final p-way equality subproblem

Without lies, at each prefix the adversary replies with the first mismatch at that digit on the \(p-1\) distinct queried children, then takes the remaining child. Queries outside the current viable children have replies common to all possibilities, and cannot shorten this. Spend at least \((p-1)(s-1)\) clean probes leaving a full last-digit sibling block. Queries inside the block now ask equality with one of \(p\) leaves; queries outside give a common reply.

Within the final block, follow the all-negative transcript until just before the number of viable leaves would drop below two. Such a stopping point must occur for any bounded successful protocol; until then the all-negative transcript is attainable. For a leaf \(i\), the current required number of lies is its equality-query count \(c_i\), because every answer was negative. At the critical point the two survivors \(a,b\) have \(c_a,c_b\le e\), while each other leaf costs at least \(e+1\). If there were \(t\) queries thus far in the block, \(t\ge(p-2)(e+1)+c_a+c_b\). A two-target adversary can keep both \(a,b\) viable for at least \(2e-c_a-c_b\) more queries: if their answers differ, use one answer until the other candidate's available lie budget is consumed, then use the other. Equal truthful answers cost neither. One further query is necessary. Hence the block costs at least \(p(e+1)-1\) in the worst case, giving the bound. Known erasures add \(u\) by erasing the first \(u\) attempts before running this adversary.

## Upper bound: prefix-shell Helly number p, then save confirmations

An honest response to a query specifies either a singleton or the union of all but one child of one prefix cylinder. Call this the response shell, with base the entire prefix cylinder. The Helly number is at most \(p\). Indeed, if two base cylinders are disjoint, those two shells already conflict. Otherwise choose a deepest base cylinder; all bases are nested. Every shallower shell either covers that base or excludes it entirely; an exclusion is a two-shell conflict. In the absence of such a conflict, all remaining restrictions on the deepest base come from shells with that very base and each excludes just one child. At most \(p\) of them witness an empty intersection. A singleton at the deepest level does not create any additional case.

Maintain an ordered list of live reports having nonempty intersection. If it is not a singleton, query a point in it. A compatible reply strictly shrinks the intersection and is appended; an incompatible reply participates in a minimal conflicting subfamily of size at most \(p\), and retire that entire subfamily, charging one lie. If the live intersection is a singleton \(x\), query \(x\). An exact answer is stored as a separate approval naming \(x\) (not appended to the live chain). Otherwise use the same repair rule. Ignore a malformed answer by retiring it alone and charging a lie. All retired sets are disjoint and disjoint from approvals.

There are at most \(b=(p-1)s\) live reports. To see this, any subsequence surviving repairs still consists of supported queries at their historical insertion points, and each remains strictly shrinking relative to all preceding live reports: removing earlier constraints only enlarges their intersection, so the original excluded witness remains valid. The sequential intersection of the shells is a set of surviving children at one prefix, possibly a singleton. A compatible query either tests and removes one child, or commits to that child while revealing at least one further matching digit. Along a fixed supported root-to-leaf path at most \(p-1\) reports can consume each digit's remaining branch options. More formally, at depth \(\ell\), with \(w\ge2\) surviving children, the potential \((w-1)+(s-\ell-1)(p-1)\) strictly decreases at each such query; compress unary passages and assign singleton potential zero.

With \(k\) charged repairs put \(r=e-k\). A wrong approval itself spends one of the remaining \(r\) lies, so stop once any leaf has more than \(r\) approvals. Check the threshold after both approvals and repairs. If \(r=0\) and no approvals exist, the live reports are clean, so simply finish the discovery process without any further checks. The process terminates because there can be at most \(e\) repairs and only finitely many intervening strict shrinks or approvals. To count:
* If \(k<e\) at stopping, there are at most \(r\) wrong approvals in total and at most \(r+1\) true approvals (the threshold changes by at most one at a step). So the number of probes is at most \(b+pk+2(e-k)+1\le b+pe\) since \(p\ge3\).
* If \(k=e\) and no approvals exist, live discovery costs at most \(b\) and repairs at most \(pe\). If a saved approval exists at the last repair, it is true, and at most one survives (immediately before that repair \(r=1\)). Stop immediately. A repair with at least two reports removes a previous live report and hence leaves at most \(b-1\) live reports; a one-report repair saves at least \(p-1\) on the repair budget instead. Either saving pays for the one approval.

For recognized erasures repeat that query and do not otherwise alter state. This adds at most \(u\).

## Exact finite controls

An independent exhaustive decision-state computation used disjoint masks \(A_j\) of leaves with exactly \(j\) inconsistencies, \(0\le j\le e\). For each proposed query and response mask \(G\), the next state is
\[
 A'_j=(A_j\cap G)\cup(A_{j-1}\setminus G),\qquad A_{-1}=\varnothing .
\]
The state wins in \(d\) iff a query puts every response branch into a win in \(d-1\); an empty or singleton union already wins. This gave binary costs \(s+2e\) for \(1\le s\le4\), \(e=1,2\); ternary costs \(5,7,9\) for \(s=1,2,3\) at \(e=1\), and \(8,10,12\) at \(e=2\). For \(p=5,s=1,e=1\) it gave 9. These finite controls are not used for the proof.
