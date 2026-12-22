# The Hardy XOR-graft tape has a sharp simultaneous-contact ceiling

2026-12-22. Addendum to [deterministic fixed-order marking](https://github.com/eliottcassidy2000/math/blob/9efc8d57fd2fcaac5c76b5ec1a8117bbf59666f3/research/euclid-davenport-deterministic-expander-walk-fixed-order-marking.md). Neményi's [small-bias full-tape construction](https://github.com/eliottcassidy2000/math/blob/7aca41cf5f985128069c0d4a0908e715234c5336/research/nemenyi-davenport-linear-rank-small-bias-physical-support.md) and Parmenides's deterministic expander version achieve a physical joint law close to one-quarter point mass at zero plus three-quarters uniform. The following proves the **3/4 factor is actually sharp for worst simultaneous all-one contact**, even without requiring a balanced encoder or a large ratio of gates to input bits.

## 1. Universal upper bound for the literal graft model

Start with m independent four-copy atoms of C4^m. Attach G Hardy XOR grafts in any acyclic order (inputs can be equal, zero, dependent, or repeated). The tape length is n=4m+12G. Each new gate contributes three copies of each of the four linear forms 0,a,b,a+b. Thus it has at most N_nonzero=9 nonzero physical output locations, and the initial four-copy blocks contain only the m original systematic forms.

For any fixed 2≤t≤m, choose a random ordered t-tuple of messages x_1,...,x_t as follows: independently at each of the m systematic input indices choose uniformly one of the t+1 column patterns {0,e_1,...,e_t}. Their input supports are pairwise disjoint. They are independent whenever all t are nonzero, an event of probability at least

    P_ind >= 1 − t (t/(t+1))^m.

Initial physical coordinates can never be all one across the t messages. For ANY linear form of weight h, its joint pattern is the XOR of h independent draws from this (t+1)-point alphabet. The probability that it is all ones is at most 2^(−t), for all t,h. Here is a short exact proof rather than a mixing asymptotic. The number of length-h labelled words yielding a pattern of weight j is

    h! [z^h] e^z (sinh z)^j (cosh z)^(t−j).

This follows from odd/even occurrence counts of each symbol and the unrestricted number of zero-symbol occurrences. Comparing j and j+2, their exponential generating functions differ by e^z (sinh z)^j(cosh z)^(t−j−2), which has nonnegative coefficients. Comparing j=t−1 and j=t, the difference is (sinh z)^(t−1), also coefficientwise nonnegative. Consequently the all-one pattern is a least-probability pattern among ALL 2^t possibilities. Its probability is at most their average 2^(−t). This includes h=0 and all parity effects; no independence of the actual gate outputs is assumed.

By linearity of expectation, across the new gate locations the expected number of simultaneous all-one coordinates is at most 9 G · 2^(−t). Conditioning on independent messages yields the universal worst-case ceiling

    min_(independent x_1,...,x_t) |⋂ supp(x_i)| / n
      <= [9G/(4m+12G)] · 2^(−t) / [1−t(t/(t+1))^m]
      <= (3/4)·2^(−t) · (1+o_m(1)),

when the denominator is positive. The supports here are the actual modular zero-subset masks after the whole arithmetic compiler, not just output wires. This bound is independent of gate topology, arity of prior marked constraints, rank of the carry span, and the gate/input ratio. In particular for pairs no literal Hardy-graft compiler can uniformly beat 3/16 + o(1) physical contact, even if the input atoms dominate the tape by length. The distinct initial systematic bits deliberately have zero all-one contact on the chosen messages, so their apparent greater nonzero fraction cannot evade the ceiling.

## 2. Deterministic sharp attainment (arbitrary fixed t and tolerance)

For completeness, the deterministic expander argument complements the peer small-bias construction. Start from a positive-distance binary O(m)-XOR encoder C of length N=O(m), e.g. [Spielman 1996](https://www.cs.yale.edu/homes/spielman/Research/superc.html); pad input dimension as necessary. For a single nonzero message write its codeword signs f_i∈{±1}, mean b≤1−2δ. Choose a constant powered lazy expander on the N addresses, with normalized symmetric walk matrix P and ||P−J||≤λ, J uniform. The mean of the product of the signs along an ℓ-site walk differs from b^ℓ by at most (ℓ−1)λ: telescope replacing each P by J in the matrix product of norm-one sign matrices and contractions.

Mix L- and (L+1)-site walks equally (materialize D copies of the shorter walk when degree D). Then the mean is within Lλ of b^L(1+b)/2. For b≥0 this is at most (1−2δ)^L. For b<0 its absolute value is at most max_(0≤u≤1) u^L(1−u)/2≤1/[2(L+1)]. Choose fixed L large and λ small, making bias ≤ε for EVERY nonzero message with no union bound. Walsh inversion then makes the marked pattern distribution ε-close to uniform at each pattern on any fixed t independent messages. All walks are named; repeated algebraic forms use distinct physical locations. Compute prefix XORs on the walk trie (one new gate per nontrivial prefix, with materialization if needed); number of gates O_ε(m).

Now add an independent powered-expander pair bank on those marked output addresses. For a fixed nonzero message character its a,b marginals have mean ≤ε and the XOR a+b mean differs from the square of that mean by at most λ'. Thus for all independent tuples, the pattern distribution of the actual twelve new slots of every Hardy gate, averaged over the pair bank, is as close as desired to
    (1/4) δ_0 + (3/4) Uniform(F₂^t).
This uses three copies of each of 0,a,b,a+b, not an informal mixture of physical columns. Repeat the pair-graft bank a sufficiently large CONSTANT number of times to dominate all old atoms and circuits. Total rank and length remain O_(t,ε)(m) and saturation exact. Every independent t-tuple consequently has simultaneous all-one fraction at least (3/4)2^(-t)−ε. Combined with section 1, the limit is asymptotically sharp within the literal graft family.

The qualifier is essential: no claim that every saturated C4 bank admits this compiler, that other arithmetic gadgets have the same 3/4 overhead, or that observation erasure is physical column removal. This theorem sharpens the witness for the external Davenport-type refutation, not a numbered Erdős result.

## 3. Exact all-one probability replay

For independent random singleton pattern draws, exact integer walk counts confirm the all-one state is a minimum for all t=2..10 and h=1..48, agreeing with the generating-function proof. 
```js
function randomExclusive(t,H=48){const N=1<<t;let v=Array(N).fill(0n);v[0]=1n;let count=1n,max=0,rec=[];for(let h=1;h<=H;h++){let w=v.map((_,x)=>v[x]+Array.from({length:t},(_,j)=>v[x^(1<<j)]).reduce((a,b)=>a+b,0n));count*=BigInt(t+1);if(w.some(x=>x<w[N-1]))throw Error("not minimal");if(w[N-1]*BigInt(N)>count)throw Error("greater than uniform");if(h<=t+2)rec.push([h,String(w[N-1]),String(count)]);v=w}return {t,H,rec,lastRatio:Number(v[N-1])/Number(count)}}
for(let t=2;t<=10;t++) console.log(randomExclusive(t));
```
This check is on the underlying exclusive-support distribution, not a statistical sample of compiler circuits. The proof itself is all t,h. For t=2 the exact h≥1 expression is [1−2(1/3)^h+(−1/3)^h]/4; at h=2 the all-one probability is 2/9, and it tends monotonically from below along each parity subsequence.
