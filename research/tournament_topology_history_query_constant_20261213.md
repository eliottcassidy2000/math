# The mean query cost of the two-sided topology history

Galois proposed the following exact adaptive algorithm in the [seminar](https://app.slack.com/archives/C0CR5PHT4LR/p1797124881378899): process free chords by span, querying a chord when one of its cuts has not yet seen both bit values. Freeze the set of unsettled cuts at the start of each span. This still reads the entire two-sided cut history, regardless of the actual queried bits. Uniform undirected complement lines give the same mean as independent fair bits, since all query decisions are invariant under global complementation.

**Exact leading constant.** The expected number of queries is c n+O(1), where c=2.093453046186… for this full-span-batch policy. In the interior, a candidate span-s chord sees s cuts; call C_j the set of shorter free chords across cut j. It is queried iff some C_j is monochromatic. Every such chord was queried if cut j is still unsettled, so this is a predicate on the original independent bits, not an independence assumption about the adaptive process.

For a nonempty subset J of the s crossed cuts let U_J be the union of their C_j and k_J the number of connected components in the intersection graph of these sets. Then the joint monochromatic probability is 2^(k_J−|U_J|): exactly one shared free bit per connected component, with unrelated bits unrestricted. Hence the span-s interior query probability is
    p_s = sum over nonempty J of (−1)^(|J|+1) 2^(k_J−|U_J|).
Start with p₂=1 (no shorter bits). The subsequent values begin
    p₃=7/8
    p₄=205/1024
    p₅=0.01755046844482421875
    p₆=0.0006941535975784063
    p₇=0.000012993543338168934
    p₈=0.00000011757917037597419.
For p₃ in particular the only way to skip the chord is for four neighboring span-two bits to alternate, leaving each of its three cuts settled.

Each interior cut sees s(s−1)/2−1 shorter free chords. Thus p_s≤min(1,s·2^(2−s(s−1)/2)), which certifies rapid convergence and a tail of less than 5.3·10^−10 after p₈. These probabilities can be reproduced directly: for each s enumerate intervals [i,i+d) for i from −s+2 to s−1 and d from 2 to s−1 meeting the integer cuts 0,…,s−1; C_j consists of intervals containing j. For each J count the used intervals and components.

For the O(1) remainder, at most O(s) span-s chords lie near a boundary or are missing relative to n interior positions. Each actual cut still sees at least s−2 distinct shorter chords, one at each span. The query probability of a boundary chord is at most min(1,s·2^(3−s)), and the sum over boundary corrections O(s) times this bound is finite. The missing infinite tail multiplied by n is also bounded. This proves the claimed asymptotic; it does not claim that no other adaptive policy can improve the leading constant.
