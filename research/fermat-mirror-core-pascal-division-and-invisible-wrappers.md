# Pascal division separates an arbitrary mirror core from nested wrappers

**Proved.** The [singleton-center decoder](https://github.com/eliottcassidy2000/math/blob/6ac0c88a28bb8a50f2300661853b30b147da3a5f/research/fermat-one-fixed-path-cycle-pascal-decoder-and-symmetry-tower.md) extends to any odd core equipped with a reversing involution. The full Hamilton path count need not remain unchanged. The mirror-fixed Hamilton paths, ordinary symmetry group, and converse symmetry group do survive, in the precise sense below.

Let the core T have q nontrivial mirror pairs and center w. Define A_T(x) as the generating polynomial of directed paths starting at w that select at most one vertex from each mirror pair, with exponent the number selected; include the empty selection. Define C_T(x) as the polynomial of mirror-fixed directed simple cycles, exponent r−1 for length 2r+1. Reversal of a path or cycle is taken together with application of the mirror. Cycles are counted modulo cyclic shifts. Any fixed cycle contains w, so it can be rooted at w.

An outer pair a,b has a→T→b and its arc either a→b (switch zero) or b→a (switch one). Wrap m times, inside out, writing B(z)=sum b_j z^(j−1) for the outer switch polynomial.

## Integral convolution and binary division

A path starting from w cannot visit the new a: to reach a it would already have to visit b, violating the one-representative condition. It can append b to any old choice, but then cannot continue. This proves A_new=(1+x)A_T. A new fixed cycle must use b in its rooted first half and cross b→a, so it exists only with the switch on, and may start with any of the old selected half-paths. Thus C_new=C_T+b_j A_T at a single step. Iterating gives, over the integers,
```
C_wrapped(x) = C_core(x) + A_core(x) B(1+x).
```

The crucial independence from the core is
```
A_core(x) ≡ (1+x)^q  (mod 2).
```
To see this, fix a subset of r pairs. For each order, the center tests one bit at the first pair. Each subsequent comparison is owned by exactly one pair, by the [owner tournament construction](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md). An odd number of lifts is possible iff every bit is tested exactly once: an untested bit gives even multiplicity, or a conflict gives zero. Starting at the already tested first pair, every edge must therefore be owned by its later endpoint. These are the reverse directed Hamilton orders of the owner tournament induced by the subset, an odd number by Rédei (also [Grinberg–Stanley](https://arxiv.org/abs/2307.05569)). Summing over subsets gives the binomial coefficients.

Since deg C_core < q, divide the measured cycle histogram by (1+x)^q over the binary field. **The quotient is B(1+x), the remainder is C_core mod 2.** The same Pascal translation again yields B. Thus knowing only the size q of the hidden core, not its orientations or precise integer cycle counts, suffices to recover every outside switch. The polynomial (1+x)^q is the Pascal row of the public [single-impulse Rule 90](https://files.wolframcdn.com/pub/www.stephenwolfram.com/pdf/statistical-mechanics-cellular-automata.pdf#page=7), under the usual light-cone indexing. This is a finite decoding identity, not a Rule 30 or Gilbreath proof.

## Invariant observables and a necessary boundary mark

The unique way to extend **each** old fixed Hamilton path is to prepend a and append b. In the first half, a can only be first (no interior enters a); b cannot be used instead because it would have to be last and does not beat the center. So the actual fixed path set is carried unchanged, independently of all switches. For q≥1 every outer pair is fixed pointwise by ordinary symmetries: forward pairs are sources/sinks; reversed pairs have extremal degree classes of size at most two, and no tournament automorphism swaps the members of an invariant pair. Every old ordinary symmetry extends, and the same holds for reversing symmetries by composing with the chosen involution. Thus all ordinary and signed towers remain those of the starting core (with the singleton innermost-triangle exception discussed in the earlier paper).

The core size is a genuine mark. One cannot decide from the exterior-board polynomial alone whether this operation used zero wrappers or treated some outer pairs as wrappers. The division result recovers the exterior only relative to the named core boundary; it is not a classification of arbitrary cores.

**Replay:** independently enumerate center-started paths with distinct pair labels, counting a path as a fixed-cycle first half iff its end points to its twin. The identity above was checked against the literal cycle histograms of 768 wrapped boards (24 deterministic marked samples at each core size 1,3,5,7, all eight outer words for each sample). The same counts verify A_core mod 2 on all of those samples.
