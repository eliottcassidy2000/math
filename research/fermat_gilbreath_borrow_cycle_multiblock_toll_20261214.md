# Borrowed Pascal cycles across several aligned blocks

Combine the [cyclic carry theorem](https://github.com/eliottcassidy2000/math/blob/e671fbbd122ccc2456d2ff97d8150836ce46003d/research/fermat_gilbreath_borrow_cycle_pascal_gates_20261214.md) with [Hadamard's multiple-block XOR charge](https://github.com/eliottcassidy2000/math/blob/c5fec7e7a2d1b5223a3973a9f9449b8fe2f4eb20/research/gilbreath_two_block_lucas_xor_toll_certificate_20261214.md). Hadamard's published multi-block generalization applies on borrow-independent phase columns. Here the same averaging still works when retaining the formerly ambiguous phases, **including the wrap coefficient**. The correct order is to divide the time-block cost *at each slot*, and then pack independent slots on the cycle. Neither operation licenses adding two overlapping charges.

## Proof

Let P and M≥2 be powers of two, 0≤r<P, and T≥1 the number of full M-blocks. Use the maximal right-deletion borrow to shear the phases down to the smallest common upper-coordinate value, exactly as in the cyclic paper. For a particular retarded pulse, record its middle mask k∈{0,…,M−1}. In each block its slot support lies in the same cyclic edge {k,k−1}. The main gate at k is the same phase vector g in every block where it occurs; the spill gate at k−1 is always the same borrow-restricted vector b. This includes k=0: at the last slot the activation bit is the XOR of the upper Lucas bits for that block and its upward neighbor, but the phase vector is still b. The activation vectors of the two endpoints of an edge need not be equal or independent.

Fix a slot and denote the observed phase words from T blocks by v_1,…,v_T. For any nonzero λ∈F₂^T form the XOR v_λ=Σ λ_j v_j and give it the single-block dictionary price c(v_λ), capped at 3 in the replay (or any correct lower bound). Each pulse active anywhere in this slot has one fixed gate and one nonzero activation word χ∈F₂^T. It contributes to exactly 2^(T−1) of the XOR reads, whether the gate at this slot is a main gate, an ordinary predecessor or the wrap spill. A zero gate or zero activation is never charged. Therefore the number of pulses contributing at the slot is at least
    
    w_k = ceil( (Σ_{λ≠0} c(v_λ)) / 2^(T−1) ).
    
The formula applies also to any linear subspace of the time test masks, using 2^(dim−1) in its denominator; an activation may then be invisible but never overcharged. One may take the maximum across such subspaces separately at each slot. One physical pulse lies in a single cyclic edge of slots independently of the block. Thus the sum of these weights on an independent set remains a lower bound on distinct pulses. Maximize that sum by the cycle dynamic program, then minimize over all alignment residues s and starts w=1,…,M. Those starts cover all M possible block alignments since they form one complete residue set. For T blocks the largest original row index accessed is (T+1)M; hence N=P((T+1)M+1) signs suffice. If n≥N+r, the path telescope has a budget H+r+1 and the minimized joint price L gives H≥L−r−1. Through the last-black collar, necessary source gap ≥2(L−r+1).

## Why a fixed cap still cannot prove the growing-collar case

This supplies a barrier for this specific certificate, independent of prime distribution. If every dictionary lookup is capped at C, then each combined slot costs at most 2C for any number of time blocks and any subspace selection. The M-cycle independent set has at most M/2 elements, so L≤CM. For any positive lower bound after subtracting r+1, one needs M≥(r+2)/C. Since P≥r+1, this scheme requires N at least (T+1)(r+1)(r+2)/C, even before reading a single prime. Thus the capped-cycle certificate cannot cover collars r≫sqrt(n) with fixed C. Increasing the number of blocks does not fix that exponent. A growing-collar proof needs a price that grows with the observed phase word, a different accounting of right-deletion pulses, or input from integer heights or odd divisibility. This is not a barrier for Gilbreath itself, for uncapped exact pricing, or for other certificates.

## Exact replay on consecutive primes

The lookup includes zero, all projected one-gate words, and all pairwise XORs, so the cap-3 price requires no fitting to the prime tape. The replay sweeps all P·M endpoint/phase configurations. Here are its exact minima:

| P | M | r | Time blocks | Prime labels N | last prime | min L | odd toll | necessary full gap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 256 | 31 | 2 | 24608 | 282059 | 640 | 608 | 1220 |
| 64 | 256 | 63 | 2 | 49216 | 601589 | 640 | 576 | 1156 |
| 128 | 256 | 127 | 2 | 98432 | 1277557 | 640 | 512 | 1028 |
| 128 | 256 | 127 | 3 | 131200 | 1744423 | 768 | 640 | 1284 |
| 128 | 512 | 127 | 2 | 196736 | 2701339 | 1280 | 1152 | 2308 |

For r=127 the two-block certificate therefore gives **512 unavoidable odd tolls** after cone length 98,559 and **1,152** after cone length 196,863. For a first orange arrival under the fixed last-black cap, these require full gaps ≥1,028 and ≥2,308 respectively. The same-prefix three-block test reproduces the 640-toll certificate of the earlier single larger block; it does not convert that bandwidth into a stronger theorem. [Exact replay](fermat_gilbreath_borrow_cycle_multiblock_toll_20261214_replay.mjs).

For this three-point cap one may use the sharper numerical ceiling w_k≤ceil(C(2−2^(1−T))) (for T=1,2,3 this is 3,5,6 respectively), though the general asymptotic barrier above is unchanged. A single-block dictionary on K observed phase bits always spans those bits: at displacement zero the full Lucas matrix is invertible and projecting rows retains full row rank. Thus even uncapped exact pricing has c≤K, and this architecture needs K at least on the order of r²/n merely to make a growing-collar bound positive. That is a necessary information budget, not a claim that the required prime-phase prices occur.
