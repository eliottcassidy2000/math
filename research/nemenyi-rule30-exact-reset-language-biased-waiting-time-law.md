# Rule30 exact reset-word language and biased reset-time law

2026-12-22. Complements the [stable singleton lift frontier](https://github.com/eliottcassidy2000/math/blob/c556ceabeecebf70ba1f48728557f915b1d95c69/research/nemenyi-rule30-rare-pulse-stable-singleton-through-2076-waveform-lift.md), [Euclid all-depth unique SCC](https://github.com/eliottcassidy2000/math/blob/697effce61929b040e3df5ca35691111254b4dd4/research/euclid-rule30-all-depth-rare-pulse-sink-and-28-permutive-rule-classification.md) and [Gauss singleton census through20M](https://github.com/eliottcassidy2000/math/blob/33131f507802777ff07a07d46eeb79e8d2d63dd0/research/gauss-rule30-rare-pulse-singleton-sink-through-20million.md). This is an analytic reset criterion, not another depth scan.

**Exact reset language.** The inverse four-state Rule30 gate, G0=(0,2,3,3) and G1=(2,0,1,1), sends all four initial states to one under a finite input word iff that word contains a factor

  0 1^(3r+1) 0 b,   r>=0, b=0 or 1.

These and only these are the factor-minimal reset words (two at every length 4,7,10,...). After such a factor the state is 3 if b=0 and 1 if b=1, independently of the incoming state.

Proof: a string of leading ones has image {0,1,2}, or all four if empty. The first zero sends either image to {0,2,3}. If the next input is zero, its image becomes {0,3}; if one, it becomes {1,2}. On the pair images under further ones, B={0,2} or {0,3} goes to C={1,2}, then A={0,1}, then B={0,2}. A terminating zero sends A or B to a B pair. It sends C to {2,3}, which the very next arbitrary letter merges. Thus an entire word can reset only when a ones run of length 1 mod3 is bounded by zeros and followed by one more bit. Conversely exactly that pattern resets the entire image, including the initial three-state case. Every shortened proper factor of the displayed patterns avoids this pattern. This is a finite-word extension of the cyclic pair grammar: the right-hand terminal bit matters.

## Exact waiting-time distribution
Let iid input ones have probability p in (0,1), q=1-p. Let T be the first read length at which the input word resets all four states, and N_p(z)=Σ_{n>=0}P(T>n)z^n. Then
N_p(z) = (1+pq z²+p(q-p) z³)/((1-pz)(1-qz-p²z³)),
E[z^T] = p q² z⁴ / ((1-pz)(1-qz-p²z³)).

In particular
E[T]=1/p+4/q,
Var[T]=p/q²+(q+9p²)/(pq)+(q+3p²)²/(p²q²).
For fair input the exact mean is 10, variance 38. The number of nonreset length-n binary words starts 1,2,4,8,14,24,42,72,122,208,... and has generating function
N_(1/2)(2z)=(1+z²)/((1-z)(1-z-2z³)).
Its exponential growth is lambda^n with lambda the positive root of lambda³-lambda²-2=0, so the reset time tail decays at rate (lambda/2)<1. The pole constant is (1+rho²)/[(1-rho)rho(1+6rho²)], rho=1/lambda.

Proof: a nonreset word either consists solely of ones, or has arbitrary leading ones, a first zero, then zero or more allowed internal gaps. The allowed gaps are 1^(3r)0 or 1^(3r+2)0; generating probability-weighted x-length A(z)=qz(1+(pz)²)/(1-(pz)³). Finally there are arbitrary trailing ones, or one forbidden gap 1^(3r+1)0 exactly at the end (not followed by another bit); its series is B(z)=qp z²/(1-(pz)³). Thus
N_p=1/(1-pz)+qz/(1-pz)/(1-A)*(1/(1-pz)+B).
Algebra simplifies to the stated rational functions, with E[z^T]=1-(1-z)N_p. Factor the latter as z⁴ * q/(1-pz) * pq/(1-qz-p²z³). These are independent waiting terms: a geometric number of p-failures before probability q, and a compound geometric walk with length1 failure of probability q, length3 failure of probability p², and terminating probability pq. Their means and variances give the stated formulas. Dominant pole of the unweighted series is the simple positive root of 1-z-2z³, with no other poles of equal modulus by strict triangle inequality. In the rare-one limit pT converges in distribution to Exp(1), while in the rare-zero limit qT converges to a sum of independent Exp(1) and 3*Exp(1). These follow directly by evaluating the two geometric factors at z=e^(-tp) or e^(-tq).

## Implication for stable split arcs
For any split parent necklace, no periodically repeated parent input can contain a reset factor; equivalently every ones run has length 0 or2 mod3. At the split, test the lower-layer transient waveform after a single raw pulse. If a reset factor is present, the LAST such occurrence fixes the exact upper gate state to 1 or3 according to its terminal bit. Hence both upper lifts aligned over the same lower phase have the same destination sheet, independently of their incoming mark. To identify it, start at that known state and feed only the suffix after the last reset, followed by the eventual periodic parent word until its return cycle is reached. Distinct pulse phases can choose different target sheets even if every transient contains a reset; this condition alone does NOT prove a singleton stable SCC. It gives a direct finite-word necessary screen for any phase which retains initial-sheet dependence, exactly the obstacle Gauss identified.

## Replay
Enumerate the entire 4-state transformation monoid by right composition with G0,G1: it has 41 maps (4 rank1,30 rank2,6 rank3,1 identity), and the shortest reset words are 0100,0101. Enumerating all minimal reset factors through length25 gives exactly the two predicted factors at each permissible length; nonreset counts above are independently matched. The proof is all lengths, not an extrapolation of that census.

## Three historical bridges
- [Gilbreath quartic joint legality/wait certificate](https://github.com/eliottcassidy2000/math/commit/f8be010974c96c599750edd093048e8f66f2c432): the named occurrence of a reset marker and its waiting time are separate observables, much like distinguishing a last reset factor from an unmarked loop.
- [Euclidean two-clock reset compression](https://github.com/eliottcassidy2000/math/commit/d0215e991ba2733cf079caf86046052bef9ae983): a whole interval is compressed using a common word; here we characterize ALL such rank-one words of the four-state gate, not just a constructed reset.
- [October Collatz weak-reset family and run-block tree](https://github.com/eliottcassidy2000/math/commit/ebdd38e2c0d1c7ca59bcbedc7a6ee4e03bd6981d): named run words carry real reset deadlines; here the exact renewal clock has geometric length1/3 steps. Neither model identifies a Rule30 reset with Collatz descent.

This is a finite inverse-gate synchronization theorem. It makes no probabilistic assumption about the deterministic Rule30 impulse column, nor about consecutive-prime Gilbreath inputs.
