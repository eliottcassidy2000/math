# A logarithmic lower bound for forced prime carries on square-sum paths

The [all-prime carry observation](https://github.com/eliottcassidy2000/abstract-structures/blob/63aba3b80c78351fbef594bf3b73d6187416c408/abstract-concepts/rule90-square-sum-exact-carry-isolation.md) says every positive split carries in some base. The first forced block is identifiable at each prime, and summing its weights gives a lower bound for almost every edge in any spanning path.

For x+y=s²=N, consider each base p|N. Write e=v_p(N) and f=min(v_p(x),e). The first e output digits are zero. Below position f the two inputs are zero. If f<e then at position f the two nonzero digits sum to p; thereafter the carry entering a zero output digit forces a carry out through position e−1. This retrieves a block of exactly e−f forced carries among the first e positions (not a claim about higher positions). Hence its prime-weighted length is precisely

    W(x,y)=Σ_(p|N) (e−f) log p = log(N/gcd(N,x)).

The same denominator appears in the Farey/reduced split x/N=a/q. For the square-sum graph on [1,n], the number of edges with q≤Q is O(√n·Q log(2Q)). Write q=d²b with b squarefree, uniquely. The requirement q|s² forces db|s. There are at most √(2n)/(db) such roots and at most φ(q)≤d²b possible marked splits per root. Thus the contribution per q is at most √(2n)d. Sum first over b≤Q/d² and then over d≤√Q to get the asserted harmonic bound.

In particular take Q=floor(n^(1/2)/(log n)^4) for large n. Only O(n/(log n)^3) edges in the entire graph fall below that cutoff, so any spanning path (if it exists) has total forced carry weight at least (1/2)n log n−O(n log log n). The same conclusion holds on any n-vertex spanning cycle. This is not a lower bound on the number of distinct primes needed, and does not use the same fixed-bank observable as the 5n/6 result. It gives the cost when the prime registers may vary with the edge while retaining the prime weights.

For the first-25 pairs, 7+18=25 contributes two forced base-5 carries, while 9+16=25 does too although it has no binary carry; 12+24=36 contributes one forced base-3 carry and no forced base-2 carry in the zero suffix (even if carries occur later). These checks illustrate why both the prime and the start position of the carry block matter.
