# Exact adaptive one-fault apex budget for a given cyclic-triple deck

2026-12-10. Combine [Euler's adaptive parity audit](https://app.slack.com/archives/C0CR5PHT4LR/p1796913339832949) with [Kaczynski's compressed noiseless palette](https://github.com/eliottcassidy2000/math/commit/72403b7b63c710e95155eda5e36d435062c5af9c). Distinct vertex addresses are unnecessary, and the short contradiction certificate survives when words are reused.

**Theorem.** For an exact old labeled cyclic-triple deck on \(n\ge2\) vertices, without scores, let \(s\) be the largest number of singleton children at a linear node of its common module tree, and \(q=\lceil\log_2\max(2,s)\rceil\). With at most one arbitrary false whole report and at most \(u\) known erased reports, the adaptive worst-case budget for this deck is exactly
\[
 q+2+u.
\]
For \(n\le1\) it is zero. The transitive deck gives Euler's universal value. In contrast a prime deck with no large linear node needs only three successful reports regardless of \(n\). A lower bound \(q+2e+u\) holds with any \(e\) arbitrary false whole reports.

## The compressed reports have local checks

Use the noiseless length-\(q\) contact words of the tree-aware construction. Call an old arc *readable* if its endpoint words differ. Any two candidates in the old deck that disagree have at least one readable differing arc: at a linear node every child pair has such a representative, and at a prime node converse reverses every cross-child arc and at least one is readable.

The \(q\) initial reports either fit a candidate, or have a contradiction involving at most three whole reports:

- A report inconsistent with the specified contacts and any possible orientation is a one-report contradiction; repeated readings of the same arc must agree.
- At a prime quotient all readable cross-child arcs specify a common choice of quotient sign. Conflicting requirements use two reports.
- At a linear quotient all readable arcs for a fixed child pair must agree on their direction. After that check, at least one reading exists for every child pair, so the quotient is a complete tournament on the children. Its failure to be a total order gives a directed triangle, using at most three reports.
  
These checks together are sufficient: choose the indicated prime signs and child orders independently and recurse. This replaces the universal audit's appeal to a wrong old triple involving a fully read labeled tournament. Unreadable old arcs do not enter the checks.

## Two further successful reports

If the initial reports fit a candidate \(T_0\), ask for the parity of the contact words twice. If the audits differ, the one allowed arbitrary fault is there and \(T_0\) is correct. Otherwise the common audit is truthful. To see uniqueness, compare any two old-deck candidates consistent with at most one initial fault. If they differ, take a readable arc where they differ. One of them, but not both, differs there from \(T_0\), so the endpoint words differ in exactly one coordinate (otherwise that candidate would need two bad reports). Parity therefore reads this arc and distinguishes the two candidates.

If the initial reports do not fit, the fault is among the indices \(J\) of a contradiction, with \(|J|\le3\). The remaining reports are clean. Assign the indices of \(J\) distinct nonzero two-bit vectors and all other indices zero. Probe the two corresponding XORs of the old contact words. If two candidate repairs disagree, take a readable differing arc. Its endpoint-difference vector is supported on the union of their two possible fault indices, a subset of \(J\) of size at most two. Its image under the chosen two-bit map is nonzero, so at least one audit reads that arc. This decodes uniquely. Each known erased attempt can be retried without changing the internal state, for an overhead of at most \(u\).

## Lower bound with feedback

If \(s\ge2\), keep all \(s\) marked sibling singletons in a contiguous block of an otherwise fixed valid quotient order. For the first \(q-1\) clean reports, partition the unresolved block by the actual new contact bit, commit to an order of its two bit classes and retain the larger class unresolved. No preceding report sees its internal order and its size is still at least two. If \(s<2\), then \(q=1\), and before any report two candidates exist by global converse. In either case choose two distinct candidates consistent with the clean prefix. On the remaining protocol, force up to \(u\) erasures and then answer the first \(e\) reports as one candidate and the next \(e\) as the other, always on the actual adaptive query. Both worlds see the same transcript and each uses at most \(e\) faults. Hence \(q-1+2e+u\) reports cannot guarantee reconstruction. For \(e=1\) this matches the construction.

Archive draws: [factored star seams](https://github.com/eliottcassidy2000/math/commit/2a226878) for local validation rather than exhausting unrelated modules; [marked 39 flags](https://github.com/eliottcassidy2000/math/commit/2b79e131) for keeping an obstruction attached to the actual read indices; [coupled tournament slot clocks](https://github.com/eliottcassidy2000/math/commit/19f63d4c) for reusing a short address across independent parts.
