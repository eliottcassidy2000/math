# Binary guarded masks: exact adaptive budget M(t+1)+t+e

In the [guarded product model](https://github.com/eliottcassidy2000/math/blob/1eff0a0d22182da4cdb9e920498fb29d2e19aea8/research/ramanujan-gilbreath-four-mask-adaptive-modulus-frontier.md) with M bits, allow up to t wrong symbols and e marked erasures; count every attempted query, including an erased one. At fixed modulus 2, the exact worst-case costs are

    fixed:     M(2t+e+1),
    adaptive:  M(t+1)+t+e.

Both are sharp also if the **only goal is to decide whether the mask is all ones**, without recovering a negative input. The tight worst-case clean-transcript cost among worst-case-optimal adaptive protocols is M(t+1) (no actual lies or erasures). At four bits and two errors, this gives fourteen adaptive versus twenty fixed reports; with three errors it gives nineteen versus twenty-eight. There is no width-dependent restriction beyond the original model’s availability of all M sites.

## Which questions are available

At modulus two each row returns zero if at least one selected even factor is present; odd factors are neutral. Thus each question is a complemented OR of its effective guard. Conversely choose address s=4M−1: every factor is positive even and any guard implements its subset OR. Relabeling 0 and 1 gives the usual OR convention. Repeated reports are independent fault positions.

The [singleton-cut lower bounds](https://github.com/eliottcassidy2000/abstract-structures/blob/4d56e1b2cb32b525f27e9ac05ac5fd023aea5c39/abstract-concepts/endpoint-graph-versus-path-cost-perimeter-repair.md) for the fixed path banks work by identifying a difference that only a named class of reads can see. The same move works against these OR pools: the all-one input x and the input x^(j) missing only bit j give different replies **only** to effective guard {j}. Distinct signatures in a fixed bank must have distance at least 2t+e+1, proving the fixed lower bound; repeat each singleton that many times.

## The last singleton forces the extra t adaptive reads

For the upper bound, query one bit until either value has appeared t+1 times, setting erasures aside. Accept that value and move to the next bit. Every reply for the losing value is a lie, so the true confirmations contribute M(t+1) reports, all losing replies together contribute at most t, and at most e attempts are erased. This also attains M(t+1) on every clean transcript.

For the lower bound, place e erasures first and simulate the all-one input with truthful answers after those erasures. The tree cannot stop until it has obtained at least t+1 singleton confirmations for every bit: otherwise that bit’s missing neighbor is still consistent with at most t lies. Find the singleton j which reaches its (t+1)-st confirmation last. Just before that query the other M−1 singletons have each had at least t+1 confirmations; j has had t. Keep the transcript unchanged to that point, then give the answer for the missing neighbor, rather than for the full input, on this query and on the next t−1 singleton-j queries. (If t=0, the truthful path already gives the required bound.) All nonsingleton-j queries get the shared truthful answer for these two candidates. Once both kinds of singleton-j answer have each appeared t times they are **still both possible**. If the tree stops asking singleton j it cannot terminate correctly. It must issue at least the (2t+1)-st unerased distinguishing read. Thus every strategy admits a transcript of length at least e+(M−1)(t+1)+(2t+1), as claimed. This is not an argument that sums over incompatible adaptive branches: the last threshold is identified on a single reference branch and the adversary agrees with it until all the other thresholds have been paid.

The same lower proof applies to any binary query family with a reference input and M opposite-decision neighbors whose sets of distinguishing queries are disjoint. The matched upper bound additionally needs singleton reads that recover the whole object.

Exact small check, by enumerating adaptive belief states for M≤4 and t≤2 with e=0: each row here is [M,t,predicted budget,success one below,success at budget,visited states].
`[[1,0,1,false,true,1],[1,1,3,false,true,5],[1,2,5,false,true,10],[2,0,2,false,true,4],[2,1,5,false,true,21],[2,2,8,false,true,80],[3,0,3,false,true,10],[3,1,7,false,true,294],[3,2,11,false,true,3896],[4,0,4,false,true,22],[4,1,9,false,true,6213],[4,2,14,false,true,513027]]`.
This extension goes beyond the [small-modulus arithmetic replay](https://github.com/eliottcassidy2000/math/blob/2585034e106ef763c365b6b3ecebc39fb7953ecf/research/gilbreath-mask-two-three-fault-modulus-frontier.md) but remains a register theorem, not a claim about the integer leading wall.
