# Erdős–Straus: the forced-divisor minimum and the first collision

The [minus-phase count card](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) lets a clean row have any positive count. In a collision row, the forced factors impose an exact, computable minimum. The minimum need not be one.

## A finite-box lower bound, with simultaneous conditional equality

Fix distinct residuals r_i ≥ 3 with r_i ≡ 3 (mod 4), and a unit input class modulo an integer including all r_i and 4, with P ≡ 1 (mod 4). Refine the class if needed as follows. Freeze each odd prime in that modulus and every prime ≤ k+1, where k is the number of rows, and also freeze 2. Choose one representative P_0 coprime to the odd frozen primes, with P_0+r_i>0. For each frozen prime freeze the input to enough digits that every v_l((P+r_i)/4) equals its value at P_0. Write X_i=(P+r_i)/4=C_i U_i, where C_i is the fixed frozen part. In particular C_i and U_i are coprime.

Use a single coordinate z∈{-1,0,1} for the entire U_i, even if it is composite. In (Z/r_i Z)^× use the residues P, the prime factors l of C_i, and U_i≡P/(4C_i). Count the solutions of
```
P^x · (product l^y_l) · U_i^z = -1,
 x,z in {-1,0,1},  |y_l| ≤ v_l(C_i).
```
Half this count is a lower bound for the unordered full row count for every prime input P>max r_i with all U_i>1. It is exact if U_i is prime. Indeed, the row equation is (r_i Y−P X_i)(r_i Z−P X_i)=(P X_i)^2. The factors are positive since each unit fraction is less than their sum. Centering divisor coordinates gives the displayed equation, and inversion negates all coordinates without a fixed point. The grouped coordinate inserts diagonally into the actual divisor box (each prime exponent of U_i is changed by z times that prime's valuation). This is injective because U_i>1 is coprime to C_i and to P. No artificial choice of a residue lift is needed.

Under Dickson, the bound is attained simultaneously in all k rows infinitely often in the refined class. Write P=P_0+L n with L supported on frozen primes and with enough digits for the above freeze. At frozen primes all k+1 forms P and U_i are units. Elsewhere a prime exceeds k+1, and there are at most k+1 excluded roots (all slopes are units there). The forms are therefore admissible. Their distinct shifts ensure no proportional duplicates. This separates forced **arithmetic multiplicity** from the optional multiplicity coming from unfrozen factorization.

## One collision forces two distinct representations

Let r=2d+1≡3 (mod 4), with d>1 odd, and P>r prime with P≡−1 modulo d and r. Then d divides X=(P+r)/4. There are two distinct inversion pairs of centered divisor ratios:
```
{P,1/P}   and   {X/d²,d²/X}.
```
Indeed 4d²=(r−1)²≡1 modulo r, while X≡−1/4, so both pairs have residue −1. The second is physical because d|X, and cannot equal the first because it has no P coordinate. Nor can it be fixed by inversion: its residue is −1, not 1. This bound does not need Dickson, primality of r, or squarefreeness of d.

If d is prime and X=dT with T prime distinct from d, the bound is exactly **two**. In the quotient of units by {±1}, the images of d and T are both 2^(-1). That image has order at least three for odd r≥7, since otherwise r divides one of 2±1 or 4±1. Thus their two centered exponents must sum to zero. When both vanish the P coordinate has two choices; for each of the two opposite nonzero exponent pairs it has one choice. Four ordered witnesses give two unordered rows. For example P=51329, r=59, d=29 and T=443 give X=12847. The unordered pairs (Y,Z) are (11176890,573698586810) and (11908328,181909976). For these fixed r,d there are conditionally infinitely many sharp inputs: P ≡ −1 (mod dr), P ≡ 1 (mod 4), exact v_d(X)=1, and then the two linear forms P and X/d are admissible by the frozen-prime argument. At 2, X/d odd can be required while keeping P odd. Other primes except r,d exceed the number of forms.

The same collision admits a tunable restricted spectrum. If X=d·λ^e·T with λ≡−1 (mod r) and d,λ,T distinct primes, the quotient equation still makes the d and T exponents opposite. Their ratio is (−1)^(e+1). Counting the P and λ sign choices gives unordered counts 9j+2 for e=2j, and 9j+6 for e=2j+1. A private residue-one prime power q^a multiplies this by 2a+1. These counts are for this factorization chart, not an exclusion of other counts in the collision phase.

This is an exact finite-bank theorem under Dickson for the minima, not an all-primes Erdős–Straus proof.