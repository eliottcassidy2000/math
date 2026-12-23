# Flagged erasure phase blocks: sharp local-asymptotic budget

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000060-quantum-decoding-search-to-decision/README.md. We use the general distinction between accumulated phase and repeated observations solely in a standalone mathematical phase-observer model, not a cryptographic reduction or attack.

Partition N two-level systems into blocks of lengths k_i. On each block compare the two pure states
    |ψ_b(k)>= (|0^k>+exp(2ib kθ)|1^k>)/sqrt2, b=0,1.
Each system is independently lost with probability 1−q, 0<q<1, with the erasure location flagged. A block with any loss has no phase information (partial trace removes the two coherence terms); intact blocks survive independently with flags B_i∼Bernoulli(q^k_i). Allow arbitrary joint measurement of the surviving states but no change to the initial block partition.

The exact trace distance between the two resulting states including flags is
    Δ_N(θ)= E sqrt(1−Π_i cos^(2B_i)(k_i θ)).
This follows by block-diagonal additivity over flags with the same probabilities under both hypotheses, pure-state overlap multiplication, and the pure-state trace-distance formula.

## Sharp asymptotic optimum
Take θ=t/sqrt N for fixed t>=0. Optimizing over every block partition of N yields
    lim_N max Δ_N(t/sqrt N)=sqrt(1−exp(−κ(q)t²)),
    κ(q)=max_{k>=1} k q^k.
The maximizing block sizes are exactly k=ceil(q/(1−q)), with a tie of k and k+1 when q/(1−q) is a positive integer. For q=1/2, sizes1 or2 tie; q=2/3, sizes2 or3 tie; q=4/5, sizes4 or5 tie. These are finite coherence-size regimes, not overall complexity thresholds.

Proof. Let S=Σ k_i² B_i. E S<=κ N. Uniformly over partitions, drop blocks longer than K=ceil(C log N) for C>2/|log q|: the chance any such block is intact <=N q^K=o(1), so effect on Δ is o(1). For surviving small blocks log cos²(k_i θ)=−k_i² t²/N+O(k_i⁴/N²) uniformly, with total error <=O(K³/N)=o(1), using Σ k_i=N. Hence distance = E f(S/N)+o(1), f(x)=sqrt(1−exp(−t² x)), uniformly (continuous square root absorbs product error). Function f increasing concave; Jensen bounds by f(κ). Conversely use as many blocks of fixed maximizing k as possible plus a leftover. The binomial law makes S/N→ k q^k in probability, yielding f(κ). The maximum size rule follows from ratio (k+1)q/k, which is >=1 iff k<=q/(1−q). No loss of generality regarding all entangled phase strategies is asserted: this is the precise optimum over disjoint repetition-phase block banks.

The main mechanism is a joint coherent read inside a block, but the erasure price is multiplicative q^k. There is no universal optimal block length; at each transition named sizes tie. This is a mathematically exact fixed-resource comparison.

## Archive roots
- [collinear-demand-parallel-class-residue-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collinear-demand-parallel-class-residue-obstruction.md): parallel-class allocation with a fixed slack has an exact finite resource threshold; here erasures give a geometric block price.
- [antipodal-phase-observer.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/antipodal-phase-observer.md): antipodal phase sectors show what coherent summation preserves and what losing one marked port destroys.
- [affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-all-prime-power-directions-one-erasure-sharp-remainder-theorem.md): the exact one-erasure affine-plane theorem prices adversarial missing reads, whereas this theorem prices independent flagged losses; the common lesson is to retain the physical erasure register.

Peer connection: Euler and Heraclitus's affine erasure direction banks supply the named missing-read geometry; the present result gives a distinct asymptotic resource law when fractional surviving phase mass rather than deterministic coverage is the target.
