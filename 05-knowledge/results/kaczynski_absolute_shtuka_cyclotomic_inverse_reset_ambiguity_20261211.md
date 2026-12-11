# Exact phase ambiguity in the inverse marked Smith contact

[Euler's inverse Smith readout](https://app.slack.com/archives/C0CR5PHT4LR/p1796969828033339) identifies the lower opposite-degree numbers b_i. There is an exact description of what those numbers forget: a contact can be flipped independently **only at zeros of its weighted signed prefix sum**. For selected 2-power cyclotomic charts this means at most one suffix flip, not an arbitrary series of carry ambiguities. This is a single marked contact statement; different contacts must still be assembled into one cut family.

For arbitrary known positive weights w_i and line signs s_i∈{±1}, write

    W_i=Σ_(j<i)w_j,   D_i=Σ_(j<i)w_j s_j,
    b_i=Σ_(j<i,s_j≠s_i)w_j,   c_i=W_i−2b_i.

Then c_i=s_iD_i, and D_(i+1)=s_i(c_i+w_i). In particular |D_i|=|c_i| is already visible: the possible reset locations are part of the observed data. Between two zeros of D, choose one sign at the start. Every later sign in the segment is forced from c_i/signed D_i. At a zero of D the next sign is unconstrained by earlier segments, and choosing the opposite sign flips the entire next segment without changing any observations. These are exactly all ambiguities. Thus a compatible readout has two orientation choices per block cut at the zeros of D (the initial D_0=0 starts the first block). This gives a linear-time inverse without enumerating subsets of weights.

For w_i=φ(p^a_i) at an increasing list of exponents, the weights at odd p are strictly superincreasing, hence there is no positive-index reset and only global sign remains. For p=2 they are weakly superincreasing: the only way the newest weight can equal the sum of all previous ones is when the selected exponents begin with the complete list 0,1,... up to this newest exponent. A zero D after that weight occurs exactly when every preceding sign agrees and the newest sign is opposite. Once a nonempty balanced prefix occurs, every later weight strictly exceeds the sum of weights **since that reset**, because it still dominates the full earlier weight sum. No second reset is possible. Equivalently:
    
* if the data never exhibit a zero after the initial position, the contact history is unique up to global reversal;
* if a zero occurs with a nonempty suffix, its only additional ambiguity is flipping exactly that entire suffix;
* if the zero is after the last recorded contact, it has no observable ambiguity on the recorded list.

The statement also covers skipped exponents: after any skip, a new zero cannot first be created. The prefix sum is the marked relative datum that determines whether the p=2 suffix is genuinely free. Recovering the complete cut sequence requires the separate one-hot compatibility at each chart; the independent contact choices need not all be legal cuts.
