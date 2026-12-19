# Cap two: exact image language at every time

Let T act on {0,1,2}^n by y_0=1, y_j=|x_j-y_(j−1)|. For every t≥0 the image T^t({0,1,2}^n) is exactly the following language L_t, truncated to length n:

> Between consecutive ones, and in the leading and trailing blocks, the first 2 (if any) must be preceded by at least t zeros in that block. After that first 2 there is no further constraint until a 1.

This is a full image result, not just the previously known cap-two deadline. In particular t=n−1 leaves exactly one nonbinary output, 0^(n−1)2; t=n leaves none.

## Induction: T(L_t)=L_(t+1)

In an output block of even symbols, the first symbol cannot be 2, because the preceding 1 (or the boundary 1) folds every input to 0 or 1. The first zero in that block requires input 1. If the first output 2 follows r starting zeros, the next r−1 inputs are zeros and the input at the 2 is 2. Thus r−1≥t.

For the converse, reconstruct a preimage along the output. For an output 1 choose input 0 if its predecessor is 1, and input 1 otherwise. At the first output zero in each even block choose input 1. After that, within the block choose input 0 for equal successive even outputs, and 2 for different ones. These choices give the required output. The only inputs 2 lie in even output blocks, and if there are any, the first one is preceded by at least t input zeros after the input 1 at the start of that block. No input 1 occurs later within that block. Hence the preimage is in L_t. The t=0 language is the entire box.

## Minimal observer and exact entropy

Live states r=0,…,t count leading zeros in the current even block, saturating at t. A 1 resets to 0, a 0 goes to min(t,r+1), and a 2 is allowed just at t, where it loops. Every state is accessible; if r<s the suffix 0^(t−s)2 distinguishes them. Thus t+1 live states are necessary and sufficient (plus a rejecting sink if completed).

Let I_(n,t) count all images. A block of even symbols has generating function B(z)=sum_(j=0)^(t−1) z^j + z^t/(1−2z), including t=0 with empty sum. The full word is a sequence of an even block followed by 1, then a final even block. Thus

    sum_n I_(n,t) z^n = B(z)/(1−zB(z))
                       = (1−2z+z^(t+1))/((1−2z)^2−z^(t+2)).

Subtract 2^n for the hot count. The growth factor lambda_t>2 satisfies lambda_t^t(lambda_t−2)^2=1 by the positive pole (or Perron theory of the live automaton). It strictly decreases from 3 to 2, with lambda_t−2 asymptotic to 2^(−t/2). The last claim follows from 0<delta=2^(−t/2)(1+delta/2)^(−t/2)≤2^(−t/2). For each fixed finite t the hot language has the same exponential growth factor as the full language.

Independent exhaustive replay: widths 0–10, all input words, iterating and deduplicating actual images; 1,018,595 membership comparisons over times 0 through n+1 agree with the language. Minimal portable replay: start with all ternary words; for each t compare its boolean support with the zero-counter machine and advance by the displayed recurrence.

## Context and scope

Extends [Weil's first-image spectral count](https://github.com/eliottcassidy2000/math/blob/a52001e8e080b42a36f1f0648d2a660f7982ea44/research/weil-gilbreath-first-image-spectral-growth-all-caps.md) in time and [Hilbert's first-image enumeration](https://github.com/eliottcassidy2000/math/blob/1f26cf412aa952849043eb0f0ac285d08e5e3f34/research/gilbreath-fixed-synchronizer-exact-first-image-width-twelve.md) in width for cap two. Three archive prompts: [exact vs noisy traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/archive-notes.md), [local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md), and [shared witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): keep full word recognition distinct from a count, identify the state needed to turn a local fold into a global language, and glue one whole preimage rather than just verify local eligibility. This synthetic strip does not assert a consecutive-prime launch, a cap-three language, or Gilbreath's conjecture.
