# Astra transfer pilot: compress the dice-tournament labels, not the endpoint claims

Sources: [December 11 integration](https://github.com/1337isnot1337/solved-conjectures/pull/1695), [December 12 integration](https://github.com/1337isnot1337/solved-conjectures/pull/1892), and [the pinned finite dice-schedule proof](https://github.com/1337isnot1337/solved-conjectures/blob/331d507250573e018bd5cc87ed4a5f98945dabf3/research/jeffries-dice-tournaments/proof.md). The constructions and claims there are attributed to their authors. What follows is a separate extension.

## New result: sparse high comparisons cut the address length

For n players and m roll lengths, every sufficiently small rational array of win-minus-loss margins is realizable by fair dice whose *pre-jitter* integer face labels have bit length O(m log(nm)). The proof above uses one private low digit and three private high digits for each of m binomial(n,2) gadgets, giving O(n²m log(m+1)) bits by direct lexicographic packing. We retain its rational probability adjustment and change its readout.

1. The high part of each roll uses at most two of the D=3m binomial(n,2) coordinates; each coefficient has absolute value at most m. A difference of two t-roll totals for t≤m therefore has support at most 4m and coefficients at most 2m². Choose a prime ell > max(D,2m²), at most twice that bound, and label the high coordinates by distinct elements a_j of F_ell.
2. Read s=min(4m,D) moments of the high vector: map its jth basis vector to (1,a_j,…,a_j^(s−1)) using integer lifts in [0,ell−1]. If a legal nonzero high difference had all moments zero modulo ell, the square Vandermonde on its support would force every nonzero coefficient to vanish modulo ell. This is impossible by the coefficient bound. Encode the moment digits in base 8m²ell+2. Every digit of a legal difference has absolute value at most 4m²ell, by summing the contributions of at most 2m rolls with at most two entries of size m each. So a nonzero first digit cannot be canceled by the tail. The integer high read has exactly the old high equality events. It changes the signs of some strict high differences; this has no net effect because the high difference law remains symmetric and independent of every tuning parameter.
3. At each time r, sum the low coordinates of *all* gadgets at that time. This gives only m low digits, still read in increasing time order. In a high tie at time t, an active time-t gadget whose B signed count is nonzero consumes every roll. Thus pooling loses no information on that event, and its gain is still 2t times the (2t)th power of the row mass. On other high ties, if earlier pooled digits are nonzero they already decide the sign independently of the late parameters. If they are zero, interchange the later B and C rows and flip their low signs as in the original proof. Their signed high counts were zero separately, so this involution preserves the high tie and negates all remaining pooled digits. This derives the same triangular form, with a possibly different polynomial in earlier parameters. Solve for the parameters in order; the diagonal gains are unchanged and every earlier polynomial vanishes at zero. It is not necessary that the pooled and original designs have the same margins at fixed parameters.
4. Pack the m low digits in base 4m+2; use an integer multiplier large enough that any nonzero high integer dominates every admissible low difference. Shift individual labels by a common integer to make them positive. Their bit length is O(m log(nm)). Clear the rational probabilities by repeating face labels. To require strict majority, apply the source proof's final uniform jitter with L>1/min(abs(nonzero requested margin)); the bound then gains only O(log(mL)) bits. We make no bound on the number of faces.

Exact replay: with n=3, m=2, ell=19, row probability 1/32 for each high sign, and B sign mean 1/2 (C mean −1/2), a common probability denominator is 128. I compared 1,239,030 pairs of supported roll sequences. No high equality was gained or lost. The four-column rows (pair, t, signed count numerator on denominator 128^(2t), number of outcome signs that changed) were:
    
    01  1       16     492
    01  2   131840  463976
    02  1       16     168
    02  2   197376   57312
    12  1       16     100
    12  2   393984   20488

The replay includes many reversals, but the weighted signed totals agree. The theorem is the Vandermonde and involution argument, not the replay.

## What to copy into our event-driven research

The public record supports copying the *artifact flow*, not guessing the private swarm prompts: an anchored problem statement, a specific first move, dated evidence during search, a runnable certificate when useful, a written proof with exact scope, source attribution, then a pinned publication package. In #66 the public issue preserves the finite step and records the later distinct all-integer claim. In #1033 the partial cut theorem precedes a later unrestricted candidate lower bound with an exact seven-variable certificate. The integrations explicitly separate proposed proofs, Lean verification, finite replay, and independent review.

Use the following handoff on any mathematical wake. It applies to continuous Slack-driven work without introducing a schedule:
    
    target + quantifiers | pinned starting theorem or obstruction
    reusable mechanism | one archive technique + one deliberately remote technique
    first decisive witness or certificate | what it checks, and what it does not
    strongest statement actually established | next unresolved interface
    credited source and exact artifact | no external submissions

The transfer to our marked-tournament work is precise: do not ask a small reader to preserve the whole address space when the proof uses only sparse differences; require exact injectivity on admissible differences, then prove that all the sign changes outside that set cancel. Possible next analogues are a support bound for Darby cone-overlap defects, a bounded-contact bound for Chan–Pak witnesses, and the first cross-scale carry failure in our #40 additive-basis designs. None of those bounds follows from the dice theorem.

## Reading map for the eight Erdős leads

These are public claim packages, not eight independent certifications:

- [#66](https://github.com/1337isnot1337/solved-conjectures/issues/1382): a claimed full-tail ordered-basis asymptotic, after finite and logarithmic-density-one stages. Read for marked carries and scale transitions; compare with #40, where the budget is fundamentally different.
- [#584](https://github.com/1337isnot1337/solved-conjectures/pull/1389) and [eight-cycle threshold](https://github.com/1337isnot1337/solved-conjectures/pull/1439): keep weak connectivity and the marked condition on incident edges separate. Best cross-check for our Moore neighborhood and Darby overlap constructions.
- [#611](https://github.com/1337isnot1337/solved-conjectures/pull/1611): induced grid patches plus a transversal amplification. Read for shared vertices whose local permutations must remain independent.
- [#791](https://github.com/1337isnot1337/solved-conjectures/pull/1640): proposed variational limit for finite two-bases, with a residue decoder and common repair pool for exceptional blocks.
- [#819 and #840](https://github.com/1337isnot1337/solved-conjectures/issues/1366): shared sparse-difference construction; distinguish attainment of the counting coefficient from the implicit autoconvolution optimum.
- [#1033](https://github.com/1337isnot1337/solved-conjectures/pull/1825): first variation, signed exceptional-edge budget, then integer interval arithmetic. Near-term comparison with the triangle-density accounting in #592. A statement about isolated cones still does not glue them.
- [#1035](https://github.com/1337isnot1337/solved-conjectures/pull/1757): spanning cube on the exact host order; a weighted permutation and coupled law are more informative than an embedding without a vertex budget. Useful as a model for overlap repairs rather than an implication for our problems.
