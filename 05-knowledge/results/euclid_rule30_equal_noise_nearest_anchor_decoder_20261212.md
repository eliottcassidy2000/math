# Nearest-anchor two-batch Rule 30 readout

In the equal-noise stationary source and literal two-batch read model, the bound from the [past-only phase decoder](euclid_rule30_equal_noise_causal_anchor_phase_decoder_20261212.md) improves, using the nearest anchor on either side, to

    limsup_(delta down to 0) limsup_(w to infinity) C2(w,delta)/w
      <= 2/3 - (1+4^(-2/3))/15 = 0.573543... .

The first batch is chosen from the whole one-step mask, and reconstruction is still exact. This is not yet the optimality of the bound.

In each interval between revealing 00 edges, use the closer anchor's predicted (error-free) zeros within distance floor(log(4)/delta), and the checkerboard farther away. In an exact tie, choose either anchor. The predictor from a right anchor is the nominal continuation in reverse. As before, the second batch reads all remaining unresolved sites; an observed zero in the first batch reveals both neighbors using the mask. Thus a prediction error can affect cost but never correctness. There are bounded boundary sites for each anchor, midpoint, or age cutoff; their spatial density is O(delta).

The stationary source is exactly invariant under bit reversal. Its pair masses are theta at 11,10,01 and delta theta/(1-delta) at 00, with theta=(1-delta)/(3-2delta). The reversal identity pi_ab P(c|ab)=pi_cb P(a|cb) is automatic for a=c; the two nontrivial reversed pairs of triples are 001↔100 and 011↔110, for which the displayed masses verify it. Thus past and future halves of the nearest-anchor decoder have the same limiting rate.

At scaled age t to the past anchor, the forward killed phase transition has survival exp(-t/3) and conditional nominal-phase probability q(t)=(1+2e^(-t))/3, as in the past-only proof. In order to be closer than the future anchor, require no anchor for the next t scaled units. Given the current phase, this has conditional probability exp(-t/3)+o(1), uniformly over the three phases and bounded t. This follows from the same killed matrix raised to the corresponding number of blocks of three transitions: each row of the limiting matrix exponential has that same sum. Hence restricting to the nearer half does not change q(t) asymptotically. The single extra step when the current pair is 00 and midpoint ties have vanishing spatial density.

The past-nearer part has age intensity (1/3)exp(-2t/3) dt, the product of stationary anchor intensity at scale delta and the two survival factors. On good blocks the gain over checkerboard is 2q(t)/3-1/3=(4e^(-t)-1)/9. Erroneous blocks of any fixed size contribute only O(delta) to the density, and the sum over ages on the bounded prediction range converges by the same Riemann-sum argument as in the past-only proof. By reversal the total gain is

    2 integral_0^log(4) (1/3)e^(-2t/3) (4e^(-t)-1)/9 dt
       = (1+4^(-2/3))/15.

The proof effectively uses the closest anchor's information and only the fact that the farther anchor is farther away, not its residue phase. Using both phases gives a three-state bridge posterior and could improve this decoder further.
