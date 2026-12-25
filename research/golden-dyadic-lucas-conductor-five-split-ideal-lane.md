# Golden dyadic Lucas layers: the conductor-five zero-inert lane and a lossless ideal split

[Cauchy's two compulsory inert layers](https://github.com/eliottcassidy2000/each-problem/commit/3958d0ba3ae434a65e2b65d5634e8ad4d3f1f9cd) distinguishes odd and even inert multiplicity. The even case has an entire exact zero-inert lane. Moreover its information can be recovered in two named ideal branches, extending the [archived paired golden ideal tower](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/05-knowledge/results/cyclotomic_depth_towers_20261004.md).

Let phi=(1+sqrt(5))/2, O=Z[phi], n=2^k, k>=1, u odd, and
D=prod_(d|u) L_(nd)^mu(u/d). Then

**Theorem.** If 5|u, every rational prime dividing D splits in Q(sqrt(5)). There are explicit integral A=a+b phi and its conjugate with
```
D=A conjugate(A),  (A)+(conjugate(A))=O,
gcd(b,D)=1,
O/(D) = Z/D x Z/D,
phi goes to (-a/b, 1+a/b).
```
The fractions are modulo D. This is an exact all-layer statement, not only a character parity check. It includes primes dividing the cyclotomic index.

## Order proof, including characteristic exceptions

Put N=4nu. From L_(nd)=phi^(-nd)(phi^(2nd)+1) and homogeneous cyclotomic inversion,
```
D=phi^(-phi_Euler(N)/2) Phi_N(phi).
```
As 5|u, D is odd by the valuation law in the linked transfer; 5 does not divide D because it divides none of the even Lucas terms (the repeated-root recurrence modulo 5). If p|D, the reduction of phi has exact order N/p^v_p(N). This follows from the characteristic-p identity Phi_(p^a m)(X)=Phi_m(X)^phi_Euler(p^a) modulo p for p coprime to m, including a=0. In particular its order is divisible by 5. At an inert p the norm of phi is -1, so phi^(p+1)=-1. This forces 5|p+1. But then p=-1 mod5 implies (5/p)=+1 by quadratic reciprocity: contradiction. The point is that the field conductor appears inside the primitive order, rather than a second read of the aggregate parity.

## Split the cyclotomic polynomial over its quadratic subfield

Let zeta be a primitive Nth root chosen as exp(2 pi i/N), and form P_+(X), P_-(X) as the product of X-zeta^j over units j modulo N having (j/5)=+1,-1 respectively. The cyclotomic Galois action shows that their coefficients are in O and conjugation interchanges them. Put h=phi_Euler(N)/2, the degree of each half. Since 5|u and k>=1, 4|h. Each half is stable under j -> -j and j -> N/2-j, because 5 divides N/2 and (-1/5)=1. Its constant term is 1 by paired inverse roots; consequently
```
P_sign(-1/x)=x^(-h) P_sign(x)       (sign is either sign).
A = phi^(-h/2) P_+(phi).
```
The element is integral since phi is a unit. Its conjugate is phi^(-h/2) P_-(phi), using conjugate(phi)=-phi^(-1) and even h/2. Their product is D.

If a prime ideal of O divided both, extend it to a prime of Z[zeta]. Reduction modulo that prime would identify zeta^j and zeta^l of opposite Legendre classes. Their reductions agree only if N/p^v_p(N) divides j-l, because the prime-to-p roots of unity retain their order and the p-part collapses. For p !=5 this implies j=l mod5, impossible. The prime 5 is excluded above. So the ideals are comaximal even if D is not squarefree.

If p divided both b and D, the equation a²+ab-b²=D would give p|a as well; then both A and its conjugate would be divisible by p, impossible. Thus b is a unit modulo D. The two evaluation maps phi -> -a/b and phi ->1+a/b identify O/(A) and O/(conjugate A) with Z/D by surjectivity and equality of cardinalities (norm D). The CRT is therefore explicit.

## Exact replay and the first lane

For u=5, D=L_n^4-5L_n²+5, and A=L_n²-2-phi, as follows directly by evaluating the quadratic factors. Examples:
| k | u | a | b | D |
|---|---|---|---|---|
|1|5|7|-1|41|
|1|15|55|-8|2521|
|2|5|47|-1|2161|
|2|15|2255|-48|4974481|
|3|5|2207|-1|4868641|
|3|15|4873055|-2208|23735900452321|

An exact integer-pair replay, 30 cases k=1..5, u=5,15,...,55, tested both norms and gcd(b,D)=1. It used N=5^a M, with (5,M)=1, and the identity
```
P_+(x)=prod_(d|M) f_chi(M/d)(x^(d*5^(a-1)))^mu(M/d)
f_+(x)=x²-(phi-1)x+1
f_-(x)=x²+phi*x+1.
```
To see it, a root of order e*5^a for e|M appears only for d multiples of e; the selected character of its 5th-root component is independent of d since chi(d/e) chi(M/d)=chi(M/e). Its total multiplicity is sum_(e|d|M) mu(M/d), zero unless e=M. All roots are simple in the individual terms. Normalize by phi^(-phi_Euler(N)/4). The ring pair product is (a,b)*(c,d)=(ac+bd, ad+bc+bd), with inverse of phi=(-1,1).

Hostile controls from exact trial division: D_(1,11)=13201=43*307, both inert, whereas D_(1,5)=41 has none. D_(2,7)=101521=7*14503 has two inert factors but 7 is a characteristic exception at its own odd index. The all-split result is not an assertion that only 5-divisible layers lack inert primes; D_(1,7)=281 is prime and split. It says nothing about the number of Fermat primes.

## Three transfers

- [Rule90 all-prime Smith law](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/research/rule90-dyadic-pair-full-smith-lucas-prime-clock.md): the Laurent symbol 3+z+z^(-1) has golden roots; assigning a prime to its exact order is the first step, assigning its two distinct local sheets is the second.
- [Dyadic Pell relay bank](https://github.com/eliottcassidy2000/math/commit/c9c7594dd20ff24f2bde20f349fa2791754ef056): exact orders make physically disjoint comparison banks. The present ideal blocks separate two named sheets within one entirely split bank.
- [Cubic depth towers](https://github.com/eliottcassidy2000/math/blob/f6c151f185598a39494c179360d9236d6a5c457f/05-knowledge/results/cyclotomic_depth_towers_20261004.md): norm compatibility alone forgets the branch; the CRT restores it. A hidden conductor contained in a phase can preclude an entire Frobenius type, stronger than canceling its total sign.
