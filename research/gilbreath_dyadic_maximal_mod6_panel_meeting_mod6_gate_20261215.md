# Two marks give the exact modulo-six meeting test on dyadic maximal prime panels

Combine the [maximal mod-six loss-parity theorem](https://github.com/eliottcassidy2000/math/blob/b383bdc36c0348e7ced24c61b4dfb150d58239a7/research/gilbreath_two_maximal_panel_exits_loss_parity_at_meeting_20261215.md) with the overlapping Rule 90 triangles. Take an interior maximal same-class mod-6 run above 3, with r core primes. Write P_0,...,P_(r+1) for the entire prime list including the two exteriors and h_i=(P_(i+1)-P_i)/2. Let H be the final height of the triangle of these r+1 gaps, and b be parity of the total losses of the two collars before meeting.

Reduction mod 2 linearizes absolute difference. With q_i=(P_i−1)/2, h_i=q_(i+1)−q_i, hence H mod 2 is Δ^(r+1)q_0 mod 2. By Lucas the only surviving addresses are the submasks of r+1. If r=2^s−1, they are precisely the two exterior addresses; H is even iff P_0≡P_(r+1) mod 4. Maximality makes the exteriors equal mod 6, so this amounts to equality mod 12. The independent mod-3 test from the loss-parity theorem gives
```
H divisible by 6 iff P_0≡P_(r+1) mod 12 AND b=1.
```
This is local and does not settle exact zero or the prime-2 wall. The two-address formula fails for other lengths on unrestricted parity tapes: Lucas then retains additional submask addresses. It does not assert all those tapes arise from actual primes.

Sieve actual primes 5 through 20,000,000 and take all complete interior maximal mod-6 runs of lengths 3,7,15. Repeatedly subtract the first and last core heights from the respective collars in absolute value; each strict reversal toggles b. The four counts below are indexed by (equal exterior mod 12,b)=(0,0),(1,0),(0,1),(1,1).
```
r     counts                         H=0       positive multiple of 6
3     24082,18118,17658,21244         12452     8792
7     725,257,297,758                   657      101
15    0,0,0,1                             1        0
```
The length-15 run starts at 19,725,473 with exteriors 19,725,463 and 19,725,751; both collars arrive at 2. The length-seven run starting at 214,433 with exteriors 214,399 and 214,483 has odd loss parity but arrives at 8 and 2, giving **6**, not zero.
