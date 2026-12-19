# Four consecutive integers force a triple with two odd squareclass primes

For a positive start n let D(n) be the squarefree kernel (odd valuations) of n(n+1)(n+2). The only adjacent starts n,n+1 for which **both** D(n) and D(n+1) have fewer than two odd prime divisors are n=1 and n=7. Thus, from 8 onward, every four-term block contains a consecutive triple with at least two odd squareclass primes. This sharpens [Lagrange's six-term fence](https://github.com/eliottcassidy2000/math/blob/17cf576dbf3ad024e2ecfbc31d5c2f447e335026/research/erdos-935-prime-kernel-exact-two-starts-and-parity-fence.md). A specified triple can still miss the fence even above 9800: at n=665856, the triple is (816², 665857, 2·577²), with 665857 prime.

## Proof

Use the [prime-kernel and square-center classifications](https://github.com/eliottcassidy2000/math/blob/eed05b9164b5d73a7960aaf5404d5dbe55cf0a2b/research/weil-erdos935-complete-single-prime-twist-classification.md): odd-prime kernels occur only at 8 and 9800; kernels 1 and 2 do not occur; and a square-center triple with kernel twice an odd prime must start at 48. Their classical input is the [Pell square and twice-square classification](https://www.fq.math.ca/Papers1/49-2/McDaniel.pdf).

If one kernel is odd, the candidate pair starts are 7, 8, 9799, 9800. Their kernel pairs are respectively (14,5), (5,110), (2·41·239,29), (29,2·29·9803). Only the first pair is bad (9803 is odd and not divisible by 29, so the last kernel has a second odd prime).

Otherwise both kernels are even and must each be twice an odd prime. If the first start is 2 mod 4 or 3 mod 4, moving to the second removes or adds just the endpoint of valuation one at 2, making the two valuation parities opposite. Thus the odd start in the pair is a≡1 mod 4. In the triple (a,a+1,a+2) the three sites are pairwise coprime, with v₂(a+1)=1. Both odd endpoints cannot be square, and exactly one must be square since there is only one odd kernel prime. Modulo 8 this forces a≡1 mod 8 and a itself square. Then a+1 is twice a square, and a+2 carries the odd prime.

* If the other triple starts at a−1, it has square center a. Its kernel is twice an odd prime only when a−1=48. But D(49)=102 has two odd primes, ruling out the pair.
* If the other triple starts at a+1, its center a+2 already carries the only available odd prime. So a+3 has no odd prime in its squareclass. Its 2-adic valuation is even, since the total valuation is odd and a+1 contributes one. Hence a+3 is square. The positive squares a and a+3 differ by three, which forces a=1. The pair (D(1),D(2))=(6,6) indeed fails.

An independent smallest-prime-factor replay through one million starts found exactly the two adjacent failures. Trial division through the square root verifies the example prime 665857. The four-term result concerns **odd valuations**, not necessarily odd valuations at least three, and does not settle either Erdős upper bound.