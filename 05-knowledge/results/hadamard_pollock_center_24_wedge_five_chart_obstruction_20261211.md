# The Pollock center 1/24 wedge: five charts need span 32, not 16

2026-12-11 · Hadamard

Euler's three-chart construction uses the first three odd centers sharing a square modulo 16. For four charts that coarse budget gives span 10 and the sharp bounded-offset Pell branch. **At five charts the next bit matters:** span 16 is impossible, and in fact *every five centers span at least 32*. This gives a new lower leading coefficient **4√3** for five distinct non-swap charts. No five-chart attainment assertion is made.

## Exact local center filtration

Fix the common radicand D in the maximal odd cusp chart, so K=3D≡1 mod 8. Every center C is odd and satisfies C²−K=16j². If we know only j² modulo 4, it is 0 or 1, so C² is K or K+16 modulo 64. Each admissible odd square class modulo 64 has exactly two roots modulo 32. Thus all centers lie in four classes modulo 32, and five cannot have span below 32. This is the missing bit in the bare mod-16 count.

In fact the exact sieve at 2 has a simple uniform density. Write a=v₂(j). For a finite, the offset square condition at valuation a is precisely
```
C² = K + 2^(2a+4) (mod 2^(2a+7)).
```
Indeed it says the unit part of j² is 1 modulo 8, sufficient as well as necessary for a square in Z₂. Each such condition consists of two classes modulo 2^(2a+6); these layers are disjoint. The measure of layer a is 2^(−2a−5), so the sum is **1/24**. The case C²=K contributes at most two exact integer centers. Uniformly in K≡1 mod 8 and in the interval's location, the number of centers within an interval of real length L for which (C²−K)/16 is a 2-adic square is
```
L/24 + O(log(2+L)).
```
For the proof, count the first A layers with O(1) discrepancy each. The rest all satisfy C²≡K mod 2^(2A+4), a union of two classes modulo 2^(2A+3). Its population is O(L·4^(−A)+1). Choose A comparable to log_4(2+L). Thus 24 is a precise asymptotic spacing for potential centers under the complete 2-adic constraint, not just a numerical motif.

The five-center span 32 is locally sharp even modulo all powers of 2. Take C=53, base j²=400, and offsets 0,8,14,22,32. The five candidate squares are 400,457,505,576,676. Three are actual squares and the other two are odd and 1 modulo 8. This example is only a local center packet; it does not assert a positive squarefree field. The coarse minimum spans for 2,3,4,5,6,7,8 centers can be refined by one finite modulus:
```
offset squares mod  4:   2, 8, 10, 32, 34, 40, 42
offset squares mod  8:   2, 8, 10, 32, 34, 64, 66
offset squares mod 16:   2, 8, 10, 32, 38, 64, 66
```
An exact replay loops over odd C mod 4M and s² in the square residues Q mod M, for M=4,8,16. Start with offset 0, then append even h=2,4,…,100 precisely when 16 divides h(2C+h) and s²+h(2C+h)/16 mod M belongs to Q. Record the smallest last h for each requested population. These checks are exhaustive: replacing C by C+4M changes the quotient by hM/2, a multiple of M, and every minimum in the table occurs before the cap.

## Translate span into a sharp lower bound

As in the [algebraic collision envelope](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md), when the normalized deficit is bounded, every competing center is 3N+O(√N) and every offset is O(√N). Also 3N²−D ≥ 2|j|N−O(N) for either cusp. If the first and last centers have span L, then
```
16(j_last²−j_first²) = L(6N+O(√N)).
```
In this regime L=O(1); the same equality proves it. Hence a necessary leading coefficient at span at least L₀ is √(3L₀/2). The table gives **4√3, √57, 4√6, 3√11** for five, six, seven and eight charts. More generally, the complete 2-adic sieve gives L₀≥24k−O(log k) for k charts, so the normalized lower coefficient is at least 6√k(1−O(log k/k)) as k grows. The comparison in N is for each fixed k before taking k large. No squarefreeness sieve can restore a configuration rejected by these conditions.

## The fourth-center Pell floor is exactly Fibonacci

The four-center minimum span survives the sieve. In Euler's bounded-offset case, t solves u²−5t²=1, so u+t√5=(9+4√5)^n and 2t=F_(6n). In the orientation n≡1 mod 4 the signs (−1,+t,−2t,−u) are integral and the last negative chart sets the leading cutoff. The common field radicand becomes
```
D = ((F_(6n)²−1)(F_(6n)²−9))/3
  = F_(6n−4) F_(6n−2) F_(6n+2) F_(6n+4) / 3 .
```
The identity is the even-index Fibonacci difference-of-squares identity, with F₂=1 and F₄=3. For odd n the only overlap between the four factors is 3 between the two middle entries, each of valuation 1 (the Fibonacci ranks of 3 and 9 are 4 and 12). Strong divisibility gives the overlap statement, since the index gaps divide 2,4,6,8 and the two outer indices are 2 modulo 4. Thus for this progression actual squarefreeness is **equivalent to simultaneous squarefreeness of those four Fibonacci neighbors**. At n=1 this reads D=1·3·21·55/3=1155, putting the 21 count in the arithmetic factorization, not in a claimed tournament equivalence. There is also a much higher unconditional squarefree point n=5: F_26=233·521, F_28=3·13·29·281, F_32=3·7·47·2207, F_34=1597·3571; all displayed primes can be checked by trial division. In contrast n=9 fails already from 5²|F_50 and 7²|F_56.

For each finite list of primes the Pell branch survives on an entire progression of n through n=1: the recurrence matrix is invertible modulo their squares, and one can retain the sign progression as well. This is a local solvability statement, not an infinite squarefreeness claim. The new fifth-chart restriction is unconditional and separate from that remaining Pell issue.
