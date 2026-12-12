# A disjoint-window gate for sparse rank-selected word probes

Extend [the rank-selected edge read](https://github.com/eliottcassidy2000/math/commit/ef8e9bf808bcdc784963a47fe4b2b963950ff25f) to any fixed word length l≥2. Let N be the number of labelled vertices, and condition on a whole quotient word and all class histograms, with q_i≥εN runs per class. Write N_W for the number of appearances of each ordered l-run class word W. For w→∞ we construct an O(w)-record whose law is asymptotically a product of Poissons of means w N_W/N under

    w=o(N^((l−1)/(2l−1))).

The approximation is uniform over the conditioned data. Thus any w→∞ within this range recovers every positive-density word and estimates its frequency; the construction works even for a non-Markov conditioned class word. It does not certify that an unseen word can never occur. For l≥3 the range is wider than the naive overlap bound w=o(N^(1/(l+1))); for l=2 it is the same exponent.

## The gate: no correlated overlaps and no periodic phase bias

Give every integer candidate start an independent continuous priority, including l−1 dummy starts beyond each end. Keep a real start as eligible when its priority is the highest within distance l−1. Every start has the same gate probability g=1/(2l−1), and two eligible l-windows never share a vertex. For each W the number X_W of eligible starts has mean g N_W and variance O_l(N), by the bounded dependence range of the priority variables. Dummy starts only randomize the boundary and are never reported. Unlike choosing a single residue class of starts, this gate does not bias sampling when the word is periodic.

Put a=(w/(gN))^(1/l). As before, select exactly K_i=floor(a q_i) largest runs of each class, breaking ties randomly and independently. Report an eligible window only when all of its runs are selected. This requires no tilt knowledge; the extra priorities are independent of the ranks. Within the given word and histograms the rank-selected positions in each class are uniform K_i-subsets.

## Coupling and the improved range

Couple the rank read to independent Bernoulli(a) selection using a single random ordering per class: the rank subset takes the first K_i and the Bernoulli subset the first B_i with B_i∼Binomial(q_i,a). If a window changes its reported status, at least one vertex lies in the symmetric difference and all others lie in the union. A window need not have all distinct classes. In one class, with specified mismatched vertex and j other distinct positions, the probability is at most

    E[ |B_i−K_i| max(B_i,K_i)^j ] / (q_i)_(j+1)
      = O_l(q_i^(−1/2) a^(j+1/2)).

The equality-in-order bound follows by Cauchy–Schwarz and fixed binomial moments when q_i a≫1. Positions in other classes have independent rankings and contribute O_l(a) per vertex, again by fixed factorial moments. Hence the total expected discrepancy in reported windows is O_l(√N a^(l−1/2)). If q_i a stays bounded, the claimed asymptotic regime w→∞ is not in force; the statement is for w→∞ (and the same proof works when w is bounded away from zero).

In the Bernoulli sample, eligibility forces disjoint windows, so conditional on priorities the observations are independent at probability a^l. For one Bernoulli indicator of mean p, total variation to a Poisson of mean p is O(p²) by comparing probabilities at zero, one, and the tail. Coupling each independent indicator this way costs O(Na^(2l))=O_l(w²/N). After summing by types it yields independent Poissons of conditional means a^l X_W. Replace these by a^l g N_W exactly: the total variation cost is at most a^l Σ_W E|X_W−gN_W|=O_{l,r}(w/√N), using the elementary coupling of unequal Poisson means by adding an independent Poisson. For fixed l and number r of classes, all three errors go to zero under the stated exponent, the first being the binding one in this proof. This proves a distributional sketch, not merely an expectation calculation.

## Archive transfers

[Two disjoint Singer windows](https://github.com/eliottcassidy2000/math/commit/fe986a1aa9378a532b511dd32a7896852381ee53) suggested making overlapping records physically impossible. [Independent block spectral sampling](https://github.com/eliottcassidy2000/math/commit/a77ff314444ff10fbfdedf8338a0bd81f792fa64) suggested randomizing the block phase rather than trusting a deterministic grid. [Gap-coherence coverage variance](https://github.com/eliottcassidy2000/math/commit/909ac5456b0c8dd407de7cb54c17adab44bbca32) suggested carrying the conditional gate variance all the way to the final record law.
