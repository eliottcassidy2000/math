# Exact block-sign endpoint chambers at prime-power depth

Let n=p^r for odd p and r≥1. Start with n+1 positive half-gaps and take n iterated absolute differences. Work on a strict chamber (none of its comparisons are ties). [At prime depth](https://github.com/eliottcassidy2000/math/blob/d5cf7959b964fe65941dfbf0761b298fd99c3a49/research/hadamard-gilbreath-prime-depth-endpoint-rigidity-and-seven-exceptions.md) an endpoint-only form mod p forces the first comparison row to have uniform sign. At prime-**power** depth it only forces the number of negative first signs to be a multiple of p; every one of those counts is realized.

More precisely, suppose comparison rows 3 through n are each uniform (their directions may differ). The chamber is endpoint-only mod p **iff**:
- the first comparison row is constant on each successive block of p signs;
- away from the block boundaries j≡0 mod p, the second comparison sign at position j matches that block's first sign up to one global sign. The boundary signs are free.

Modulo independent *global* sign normalization of each row, this gives exactly 2^(2(p^(r−1)−1)) chambers, including nonuniform first rows when r>1. None of these chambers is endpoint-only mod p².

## Invert the signed differences

Let s_i, i=0,...,n−1, be the first signs, and t_j, j=1,...,n−1, the second. The uniform upper rows give, up to a global sign, the signed binomial coefficients
```
b_j = (−1)^(j−1) binom(n−2,j−1)   (1≤j<n),     b_0=b_n=0.
```
Write w_j=t_j b_j (also zero at endpoints), and a_i=s_i(w_(i+1)−w_i). The top row coefficients are, up to sign, differences of successive a_i with endpoint coefficients ±1. So the form is endpoint-only exactly when all a_i are equal mod p. This dual argument also shows without any upper uniformity that the number of negatives in s is divisible by p: before multiplying by s, the coefficient row entering the first differences must be a constant unit times s if the endpoints are the only survivors. That coefficient row has sum zero (it comes from at least one further difference). For odd p, Σs≡0 is exactly the stated restriction.

Modulo p, (1−X)^(n−2)=(1−X^n)/(1−X)^2, hence b_j≡j. In each block the sequence w_j starts and ends at zero and has w_j=±j inside. For successive nonzero j,j+1 in a block, switching signs would make w_(j+1)−w_j=±(2j+1), not ±1: equality could occur only if one of j,j+1 were zero. Therefore t is constant within each nonzero block, its gradients there all equal its block sign, and s must match it up to one global unit ±1. The block endpoints have w=0 regardless of t. This proves necessity and sufficiency and gives the count after normalization. Choosing the blocks independently proves sharpness of the general first-negative restriction. Every displayed sign pattern is a genuine strict chamber: lift positive output rows backwards by integrating the prescribed signed differences and shifting each lifted row by a constant so all entries are positive.

## The second digit cannot be recovered from the endpoints in this family

At r=1 this follows from [the signed-route obstruction](https://github.com/eliottcassidy2000/math/blob/89894e7b6fffcca794712216ba164b49ba1d584e/research/gilbreath-prime-depth-endpoint-precision-obstruction.md). For r≥2 normalize the global relation above so s,t agree inside each block. Relative to the completely uniform stencil, only the two a entries immediately adjacent to each boundary j=lp can change; their errors are ±(s t−1)b_j. Here v_p(b_j)=v_p(j), by the binomial identity with binom(n−1,j), a p-unit. At the top source j=p^(r−1), the uniform coefficient has valuation one (v_p binom(n,j)=r−v_p(j)). If r≥3 both errors at that source are already divisible by p². If r=2, the two neighboring sources j±1 each have uniform coefficient of valuation 2. Each receives only one of the two boundary errors, since p≥3, so both neighbors can vanish mod p² only if both errors vanish mod p² (equivalently both adjacent signs agree with t_j). Then the coefficient at j still has valuation one. This proves the precision obstruction within the stated family.

## Tape and actual-prime check

For p=3,n=9 the strict integer tape 1, 19, 38, 59, 34, 17, 16, 49, 146, 371 realizes first signs +++---+++ and second signs +++--+++, followed by uniform rows; its apex is 1 and its endpoint difference is 370. Among 999,990 length-ten consecutive odd-prime windows through 15,485,863, the corresponding nine-half-gap sign test found 0 strict uniform and 0 strict mixed instances *in this family*. Replay: sieve odd primes from 3 through the endpoint, form consecutive half-gaps, and check the two block conditions and strict uniformity at every remaining comparison. This does not exhaust all endpoint-only depth-nine chambers, and gives no infinite estimate for actual consecutive primes.
