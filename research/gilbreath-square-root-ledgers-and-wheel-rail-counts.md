# Subexponential interior ledgers and wheel-aware inverse Gilbreath counts

Start with the [Pascal-rail iterator](https://github.com/eliottcassidy2000/math/commit/83ce26b5ce9c5e9bccd2b419763b0f05eafb055c) and [its guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aeb1d19cf8e8c48b74aa351b0140a328ff703625). In a reverse difference cone with prescribed wall word, a positive subtraction at interior site (j,i) contributes b times binom(n−j,i) to the half-deficit D at the endpoint, where b is its actual positive right parent. The two exterior rails are counted after choosing the interior ledger. The earlier algorithm was exponential in D. The interior enumeration is actually **exp(O(sqrt D))**, and one can add a prime-wheel screen on the same left rail without coupling the two rails before the last gate.

## The budget, rather than the number of eligible sites

Let ell=n−j and call binom(ell,i) the bare price of an interior mark; i=0,ell are excluded. Among sites with bare price at most u:
* The two first inner rails i=1,ell−1 at most give 2u sites, since the price is ell.
* Every other site has price at least binom(ell,2) and hence ell=O(sqrt u). Even counting the entire remaining short triangular block gives O(u) sites.

Consequently the nondecreasing list of their bare prices has w_j>=j/C for an absolute C. A feasible support has total bare price at most D, since each actual b is a positive integer. Count supports by exponential tilting:
```
number <= exp(lambda D) product_j (1+exp(-lambda w_j))
       <= exp(lambda D + C/lambda).
```
Choosing lambda=sqrt(C/D) proves the square-root exponent (D=0 has only the empty support). To enumerate, list sites of price at most D, sort, and grow subsets in increasing site-order while tracking their bare sum. The number of visited partial supports is bounded by the same subset count up to a polynomial overhead. Recompute actual parent heights in causal order and reject illegal marked supports; then use the old two independent rail DPs. This gives exp(O(sqrt D))*poly(n,D) arithmetic operations. The same argument when both predecessors are observed uses the sum of their half-deficit budgets, because the two binomial rows sum to the apex row for earlier marks.

There really can be exp(Omega(sqrt D)) feasible *interior supports*. Set the wall to a lone 1 at wall position 2. At each site i=1 whose depth from the apex ell is in [2,m+1], the right parent (at i=2) equals 1 regardless of these marks: none can travel to the right. With n>=4m+4, its left parent is at least j−1−2m>=1, so any subset is legal when all other choices are additions. Each mark costs ell, hence all 2^m supports fit under D=sum_(ell=2..m+1) ell=Theta(m²). This establishes the order of the exponent for a method enumerating supports, not a computational lower bound for counting.


## The unrestricted bare-support entropy has the partition constant

This is a count before legality/actual-parent tests, on a deep enough cone to include all eligible sites. The two rails of distance one from the edge provide two sites of each integer price ell>=3, plus one of price 2. All remaining sites with price at most u number O(sqrt u): distance two gives O(sqrt u) sites directly, and from distance three onwards ell=O(u^(1/3)) and the distance itself is O(log(2u)), since binom(ell,i)>=2^min(i,ell−i). Their contribution to the tilted log product is O(lambda^(-1/2)) by summation by parts. For the first rails,
```
2 sum_(ell>=1) log(1+exp(−lambda ell))
     = (pi²/6)/lambda + O(1).
```
This is a Riemann sum, using the integral of log(1+e^(−x)). Optimizing the budget tilt gives log bare-count at most pi*sqrt(2D/3)+O(D^(1/4)). The matching leading lower bound already holds on the two first inner rails. To see it, draw their independent tilted inclusion bits and use lambda=sqrt((pi²/6)/((1−epsilon)D)). The bare price has mean (pi²/6)/lambda²+O(1/lambda) and variance O(lambda^(-3)), from the corresponding sums or integrals. Hence for fixed epsilon>0, a proportion 1−o(1) of tilted mass lies between (1−2epsilon)D and D. Untilt this band and let epsilon go to zero. Thus the logarithmic leading constant is precisely pi*sqrt(2/3) for the bare enumeration. The feasible-subset construction above proves the correct square-root order but does not claim this same sharp constant after legality and wheel tests.

## Screen admissible arithmetic without storing top rows

The reconstructed top gaps x_0,...,x_n are the successive heights on the *left* exterior rail (the last is the apex). Define the candidate prime offsets P_0=0 and P_(j+1)=P_j+2 x_j. Discard zero gaps. For a fixed finite wheel W and a specified initial residue a modulo W coprime to W, extend each left-rail DP state from accumulated toll d to (d,P_j mod W). After each new gap, reject the transition if gcd(a+P_(j+1),W)>1. This multiplies left-state space by at most W. Interior choices are already fixed, and right exterior marks never reach this left rail before the last gate, so the original independent right histogram still glues at the end. Apply the last modular test after that final apex choice.

If the start is not specified and each shape should be counted once, keep the set of seen offset residues for each prime q dividing W in the left state; the counts must not sum separately over possible starters because one shape can admit several. Require every such residue mask to remain proper, with an analogous last-gate test. This counts exactly the W-admissible shapes. A full tuple of n+2 points needs only primes <=n+2 for all-prime admissibility, though tracking that growing bank is not covered by the fixed-wheel running time. Neither test establishes that an admissible shape occurs as consecutive primes. It does separate a genuine arithmetic obstruction from a large final subtraction which does not constrain the earlier interior.
