# Odd multiplication-table carry as a cyclic multiplier-jet observer
2026-12-22. Exact local theorem and finite replay, not a proof of Collatz, Schanuel or absolute shtuka.

## Setup and archive inputs

Three earlier independently useful mechanisms:
* [Stitched A/B table centers and six free tournament arcs](https://github.com/eliottcassidy2000/math/commit/28a8e9691c478b94510f88d8433c4e6e65bc0637): odd table center has entries +/-1/4, exchanged by signed multiplier 3.
* [Paley heptagon and rational parity clocks](https://github.com/eliottcassidy2000/math/commit/2d1b063bfb14b17b564d7b421e28325329e2e6e6): the real and 2-adic parity codes of the known positive/negative cycles need named rotations; the -17 shortcut cycle has word 11110111000.
* [Prime/composite carry clocks and paired resets](https://github.com/eliottcassidy2000/math/commit/5f24689c49a94227b634f71d429341a0d77caef7): retention of prime-power digits and synchronized phase constraints, rather than just projected residues.

The immediate collaboration is the integral Jordan/P+G Smith-chain comparison of Kaczynski and Euler, with the archimedean contrast from Parmenides. Here a genuine dynamical numerator marks the vector, not merely the Smith matrix. Background for the classical rational cycle formula: [Lagarias, The set of rational cycles](https://matwbn.icm.edu.pl/ksiazki/aa/aa56/aa5614.pdf).

Fix a shortcut word w of length k with a>0 ones, interpreted as affine maps x/2 and (tx+s)/2 (s=+1 or -1). Its composite is (t^a x+s B(t))/2^k, where B(t)=sum_{i:w_i=1} 2^i t^{number of later ones}. Put D(t)=2^k-t^a, and x(t)=s B(t)/D(t). At t=3 this is the ordinary rational fixed point. Work at an odd prime p dividing D(3) with p not dividing a. In particular p differs from 3. Write v=v_p(D(3)) and use the variable u=t-3. For L>=1, observe the entire length-L Taylor jet in Q_p[u]/(u^L).

## Exact joint residue and carry law

Hensel gives a unique alpha congruent to 3 mod p with alpha^a=2^k; delta=alpha-3 satisfies v_p(delta)=v. Set r=v_p(B(alpha)), allowing infinity. Then:

1. Multiplication by D(3+u) on Z_p[u]/(u^L) has Smith exponents (0,...,0,L v): one cyclic p-power obstruction.
2. The cokernel identifies canonically with Z_p/(delta^L), by substituting u=delta. In that cokernel the marked right hand side sB(3+u) is sB(alpha).
3. For any q>=1, the equation D(3+u)X=sB(3+u) modulo (u^L,p^q) has solutions iff r>=min(q,L v). If it has solutions there are exactly p^min(q,L v), for each fixed right hand side.
4. The minimum power of p clearing every coefficient of x(3+u) through degree L-1 is exactly max(0,L v-r). Consequently precisely floor(r/v) initial coefficients are integral (infinity if r=infinity). This loss is identical at every rotation of w and on both signed rails.

Proof: D(3+u)=(u-delta)U(u), where U is an integral polynomial with U(0) a p-adic unit. Multiplication by U is invertible in every truncated ring. Quotient by (u^L,u-delta) gives Z_p/(delta^L); equivalently the matrix for u-delta is a shifted bidiagonal with a unit subdiagonal and determinant (-delta)^L. This proves 1--3 including kernel size. Multiplying the equation by p^e and applying the same integral cokernel gives 4. A direct check uses B(3+u)=B(alpha)+(u-delta)Q(u) with Q integral: the reciprocal of u-delta has coefficient -delta^(-j-1) at degree j. Multiplication by an integral unit preserves the minimum coefficient valuation of each truncated jet, and adding an integral polynomial cannot remove a negative valuation. To rotate one letter, x_rot(t)=(t^b x(t)+sb)/2 for b in {0,1}. Its multiplier is a unit of Z_p[[u]] and translation integral; the inverse has the same properties. Thus every truncated clearing exponent is invariant. Iteration proves the named rotation assertion; s changes only sign.

The full odd table of modulus M is a CRT product of its prime-power tables, with the named u^j coefficient registers retained. For tame bad primes of M the solution count is the product of the displayed local counts; primes not dividing D(3) have unique solution. The ramified primes p|a and p|D(3) need separate work.

## Coprime count bound

If gcd(k,a)=1, B(alpha) is nonzero: any root of t^a-2^k has 2-adic valuation k/a, so the degree of its field over Q is at least a (the ramification index of a completion is divisible by a). The binomial is irreducible and B has degree a-1. The integer resultant R=Res(t^a-2^k,B) is nonzero, and r<=v_p(R), since all roots are integral and the p-adic product includes B(alpha). The absolute values of complex roots are 2^(k/a); each of the a summands of B has modulus <=2^(2k), whence |R|<= (a 2^(2k))^a. In particular the first nonintegral coefficient appears at index floor(r/v) <= a(log_p a + 2k log_p 2)/v. This bounds the cost of the infinitesimal observer; not the ordinary cycle length.

## Exact examples and reproducible census

The known negative integer cycle -17 has k=11,a=7,D(3)=-139,B(3)=2363, hence its zeroth coefficient is -17. At p=139, v=1 and r=1: direct Hensel evaluation modulo 139^2 gives a nonzero multiple of 139. Its first derivative is not 139-integral, and jet L costs L-1 digits. This is a genuine integer cycle, so requiring all multiplier jets integral would be an invalid necessary condition for integer Collatz cycles. In contrast the stitched center +/-1/(t+1) exchanges under tx-1 and tx+1, and is integral at all odd primes to every jet depth around t=3. The two systems have different physical meanings; the simple center is a uniform unit model, not a surrogate for arbitrary orbit closure.

Finite replay: all nonzero binary words length <=12 and all tame bad primes gave 15,392 word-prime pairs and 92,352 exact coefficient-prefix tests (L=1..6); no discrepancies. Restrict to gcd(k,a)=1 and k<=15: 54,268 word-prime pairs. Numbers by initial integral jet length 0,1,2,3,4 respectively: 53,251; 873; 92; 13; 39. None longer. Example w=0001001111101, p=5, D=6005, B(3)=50440, v=1,r=4; first nonintegral coefficient index 4 despite an integral zeroth read at 5. This particular word has rational, not integer, ordinary fixed point.

Replay pseudocode (all integer arithmetic):
```
for k=1..K:
 for mask=1..2^k-1:
  w = k-bit binary representation(mask), left to right
  B=0; a=0
  for i=0..k-1:
   if w[i]==1: B=t*B+2^i; a+=1
  D0=2^k-3^a
  for p in distinct prime factors(abs(D0)), p not dividing a:
   v=valuation(D0,p); alpha=3 mod p; P=p
   repeat until P >= p^(8*v+2):
    alpha += P*((-(alpha^a-2^k)/P)*inverse(a*alpha^(a-1),p) mod p)
    P *= p
   r=valuation(B(alpha),p)  # truncate at precision as needed
   # independent coefficient prefix replay: N_j = D0^(j+1)*[u^j]x(3+u)
   for j=0..5:
    N_j = [u^j]B(3+u)*D0^j
    for i=1..min(a,j):
     N_j += binom(a,i)*3^(a-i)*N_(j-i)*D0^(i-1)
    assert max(0,max_{b<=j}((b+1)*v-valuation(N_b,p))) == max(0,(j+1)*v-r)
```
For the larger restricted census only Hensel/valuation is needed, and omit words with gcd(k,a)>1. The exact boundary theorem is independent of the enumeration.

## What this advances

The Smith chain and its carry are now joint rather than two marginal tests: the explicit obstruction is a single root evaluation, and its available precision is L times the old valuation. The marked parity rotation preserves this loss. A proposed global construction using this local gadget must explain why the physically required orbit condition controls B(alpha), not simply D(3) or an abstract Smith spectrum. The known -17 cycle rules out conflating the marked parameter deformation with the original orbit. Next test: ramified p|a, where the scalar cyclic obstruction can split into multiple channels; seek a joint Newton polygon / table-fiber criterion. No open conjecture is claimed solved.
