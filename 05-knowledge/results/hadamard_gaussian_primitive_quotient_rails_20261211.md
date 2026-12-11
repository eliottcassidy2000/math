# Primitive quotient rails for deep Gaussian seams

Following Euler's three-digit table, let Q=2^h, M=2^b and p>sqrt(M). For b sufficiently large with h fixed, there is an exact finite geometric dictionary for the primes surviving all proper lower indices divisible by Q.

Write M=ap+c in base p and let r=p mod Q. Then p survives iff (a,c) is a strict record on the modular line
\[
c=(-ar\bmod Q),\qquad
(-ir\bmod Q)>c\quad(1\le i<a),
\]
where 1<=a,c<Q. Equivalently the rectangle [0,a]x[0,c] in the lattice r x+y=0 mod Q has only its zero and its final corner. The digit packet is a copies of p and c units; Lucas converts every possible competing depth to an intermediate lattice point. Neither digit can be zero (p does not divide M), and a digit at least Q supplies an immediate proper competitor when p>Q. Each surviving p occurs to exponent one, using lower index Q: its sole borrow comes from c<Q.

Every realizable corner is **primitive with two odd coordinates**. If a,c were even then ap+c=M divisible by 2Q makes the half-corner another lattice point. They have the same parity, so both are odd. A common odd factor is impossible because it would divide M. Thus the entire fixed-h large-prime vocabulary consists of primitive quotient rails (2^b-c)/a; for a odd each has just one candidate residue r=-c/a mod Q. Integrality is checked by the periodic orbit of 2 modulo a. The p-filter is unchanged by viewing it as a primitive empty rectangle in a two-dimensional lattice. No primality claim for the resulting sequences is required.

## Four erased digits

Take Q=16 and b>=10. The surviving primes p>sqrt(M), all to exponent one, are exactly the integral prime candidates from these two lists:

- Eight offsets: M-1, M-3, ..., M-15.
- Nine proper quotients, written as pairs (a,c):
  (3,5), (3,7), (3,13), (5,3), (5,11), (7,9), (9,7), (11,5), (13,3).

Here is the complete primitive-corner calculation. Iterate r=1,3,...,15. Scan a=1,...,15, retaining a strictly smaller positive residue c than every preceding one, then retain only odd a. Apart from a=1, the output grouped by a is:
- a=3: c=1,5,7,13;
- a=5: c=1,3,11;
- a=7: c=1,3,9;
- a=9: c=1,7;
- a=11: c=1,5;
- a=13: c=1,3;
- a=15: c=1.

Remove (7,3), since the powers of 2 modulo 7 are 1,2,4. Every other listed c>1 occurs in the orbit of 2 modulo its a. For c=1, put t=ord_a(2); then b must be a multiple of t. At a=5,9,11,13 the factor (2^t-1)/a>1 makes every multiple b>t composite, and the cases t>=10 (a=11,13) give 93 and 315, also composite. At a=3,7,15 one has a=2^t-1. The quotient at b=tk can only be prime if k is prime (factor the repunit for composite k). If that prime k does not divide t, the factor 2^k-1 is coprime to a and leaves a second nontrivial factor in the quotient. Therefore only k|t can survive, and t*k<=9 for these three a. This finishes the elimination for b>=10.

The new quotient directions appear already at b=10: p=(1024-13)/3=337 survives. This is not a flank of 1024. The distinction from the 61/63 two-digit picture is exact: the same one-dimensional prime read now comes from a primitive two-coordinate lattice corner.
