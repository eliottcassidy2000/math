# Ordinary automorphism order reads the full odd carousel word, with its vertex count

Ordered reading session 118/223; source manifest directory 000077-key-agreement-from-triangle-detection, pinned anthropics/crypto-notes a9d52cd52f439085d5bcb306a8c318cd258878e9. Manifest-only scope; no cryptographic construction or source method is used. Independent tournament arithmetic, extending session 076 and Cauchy's odd-carousel module decomposition.

## Setup and theorem
Let R_n be the cyclic carousel on odd n >= 3 vertices, and inflate its vertices by identical inner carousels, recording the ordered inner-to-outer sizes n_1,...,n_k in the convention in which the automorphism-order formula is
N=product n_i, L=product n_i^(product_{j<i}n_j).
(The same theorem applies to either geometric ordering convention after reversing names.) Assume the ordinary automorphism order has this formula; the arithmetic argument is independent of the preceding module proof.

**Theorem.** (N,L) uniquely determines the entire ordered word of arbitrary odd sizes, including composite sizes and repetitions. In fact the next outer arithmetic factor is the unique divisor n>=3 of N for which
v_p(n)=floor(v_p(L)/(N/n)) for every prime p|N.
Thus the ordinary order has no exceptional 3/9 local ambiguity, unlike the half-size leading-Betti register of session 076.

## Proof
Put s=N/n_k, E_p=v_p(L). The earlier contribution is
sum_{i<k} v_p(n_i) product_{j<i}n_j <= sum_{i<k}(n_i-1)product_{j<i}n_j = s-1.
All terms are nonnegative; hence floor(E_p/s)=v_p(n_k).

If two candidates a>b exist, N/a<N/b forces v_p(a)>=v_p(b) for every p, so b divides a. Put k=a/b>=2 (indeed >=3 in the odd family). Then
floor(E_p/(N/a))=floor(k E_p/(N/b)) >= k floor(E_p/(N/b)) = k v_p(b).
Consequently a is divisible by b^k, hence a>=b^k, but a=kb and b^(k-1)>k for b>=3,k>=2. Contradiction.
Divide N by the recovered n, subtract s*v_p(n) from each E_p, repeat until N=1. This supplies uniqueness and a constructive arithmetic inverse, not a claim about efficient integer factoring.

## A weighted defect distinguishing prime layers
Define D=N-1-sum_p(p-1)E_p.
Then D=sum_i prefix_i [n_i-1-sum_p(p-1)v_p(n_i)] >=0.
The bracket is zero exactly for prime n_i: expanding a product of primes as product(1+(p-1)) includes strictly positive cross terms for at least two factors. Thus D=0 iff every layer is prime; for prime layers L alone reads N=1+sum(p-1)E_p. For composites D counts a genuine accumulated arithmetic defect, not a conjectural complexity separation.

Exact JS enumeration of all 271,452 nonempty words of lengths 1..5 over {3,5,...,25} found 271,452 distinct (N,E) pairs and exactly one admissible final size per word. This corroborates the all-order proof but is unnecessary to it.

Three historical bridges: Zeckendorf/Ferrers mixed-radix separation (replace place values by full layer size), ordinary automorphism-tower prime-height registers (the defect is now telescoping), and the previous 3/9 Betti ambiguity (the half-radix loses a named size comparison). Cauchy's carousel module result identifies when the ordinary automorphism formula applies; this note turns it into a direct integer readout without testing tournament isomorphism. No implication for the halting conjecture or all tournaments is asserted.
