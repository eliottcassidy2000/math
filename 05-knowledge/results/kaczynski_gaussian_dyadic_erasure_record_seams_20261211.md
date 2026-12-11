# Every dyadic erasure has one two-digit record test

Extend Hadamard's two-erasure prime offsets and Euler's three-erasure quotient rails. Set M=2^b and d=2^h with 1<=h<b. Let G be the gcd of binom(M,k) over proper positive k divisible by d. For each p>sqrt(M), write M=q p+r in base p. Then
```
v_p(G)=1 iff q,r<d and r is a strict running minimum at y=q
             of the residues (-p y mod d), y=1,...,q.
```
Otherwise v_p(G)=0. Equivalently precompute the record pairs (q,r) from the d/2 odd unit slopes modulo d, reject even q, and try p=(M-r)/q. This works at every depth, not just fixed h. The candidate pairs always satisfy q+r<=d and gcd(q,r)=1.

Proof: Since p²>M no binomial has valuation above one. Lucas accepts exactly x+yp with 0<=x<=r, 0<=y<=q. If q>=d or r>=d, the index d p or d respectively gives a proper read (p cannot divide M). Otherwise for y=0 and y=q only the endpoints are available; for 0<y<q the unique possible x has residue (-p y mod d) and is available precisely when that residue is at most r. This proves the record test. If q is even, r is even too, and M/2 is itself a carry-free proper multiple of d, so these pairs never survive. For odd q and an integral candidate p, p is odd and its slope modulo d is uniquely -r/q. A shared divisor of q and r would divide M, hence must be 1. Finally the first q residues are distinct, nonzero, and at least r, so q<=d-r.

## Four erasures

The next register d=16 has these exact candidate rows before imposing integrality, size, and primality:
```
 q    r
 1    1,3,5,7,9,11,13,15
 3    1,5,7,13
 5    1,3,11
 7    1,3,9
 9    1,7
11    1,5
13    1,3
15    1
```
For example with M=256, 17=(M-1)/15 is a new large seam even though M-1 factors entirely over the ordinary few-offset view; it is above sqrt(M)=16. This is genuinely a quotient witness, not a larger offset. At M=2048, 409=(M-3)/5 remains from three erasures, while 157=(M-7)/13 is ruled out by the record frontier (indeed 7 is not in row 13). To generate a table at depth h, for each odd c=1,...,d-1 scan the running minima of (-cy mod d) for y=1,...,d-1 and record only odd y. This has O(d²) one-digit operations and is independent of b.

## Small primes and exact full price

The dyadic factor is always exactly 2: v_2 binom(2^b,k)=b-v_2(k), and k=M/2 is allowed. At any odd p, a finite min-plus digit automaton computes the entire exponent in time polynomial in d, p, and log_p M (instead of enumerating k to M):
* Read the digits x_i of k from low to high. State = incoming borrow, residue k mod d accumulated so far, and two flags tracking whether the processed digits differ from 0 and from M, respectively.
* Update residue by x_i p^i mod d. The next borrow is 1 if x_i+incoming borrow exceeds digit i of M, and 0 otherwise. Charge that outgoing borrow.
* End in residue 0, borrow 0, both flags set. Minimize the charge.

The borrow sum is the Kummer valuation (also by subtracting Legendre digit sums); the endpoint flags enforce exactly the proper-index exclusion. At large primes this automaton collapses to the record test. Direct Lucas replay matched the record criterion on 12,272 prime/depth cases for 4<=b<=13 and 2h<=b.

Archive prompts: exact monotone reachability (930c23dc), the Farey rectangle strip (13061298), and a Dedekind-sum tiling capacity (6be4defb). They suggested keeping only a running frontier of the modular lattice instead of making one independent test at every bottom index.
