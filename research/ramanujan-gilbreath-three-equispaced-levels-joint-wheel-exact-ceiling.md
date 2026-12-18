# Sharp three-wheel ceiling for a three-level corridor

Take sites 2(Ai+cS_i) for i=0,1,..., with S_i∈{0,1,2}, c>0 and A>2c. Fix three distinct odd primes p<q<r not dividing c. We may choose A invertible at these primes and choose which residues to omit. The [two-level, two-wheel ceiling](https://github.com/eliottcassidy2000/abstract-structures/blob/11eeea9f121b7ada59f6cae9f67a5921271c69fa/abstract-concepts/gilbreath-two-level-corridor-joint-prime-wheel.md) follows from the circular separation of two CRT conflicts. At three equally spaced levels, **an exact signed additive triple** replaces the two-point separation.

Put M=pqr. Define L as the minimum of 2 max(|X|,|Y|,|Z|) over signed integers with
```
X+Y=Z;
r divides X,  p divides Y,  q divides Z;
each of X,Y,Z is nonzero modulo the other two primes.
```
Then the maximum initial number of sites simultaneously admissible at the three wheels is **M−1−L**. For the wheels 3,5,7 this is **84**. This local sharp ceiling does not assert a plateau, admissibility at additional primes, or actual consecutive primes.

## Six conflicts form one signed triple

Normalize each wheel to i+t_j S_i with t_j=c/A mod its prime. By CRT we can choose every tuple of nonzero t_j. If omitted residues are h_j, the only way all three symbols can be blocked at one index is that each prime blocks a different symbol. Thus the impossible indices are the six distinct CRT classes for permutations of 0,1,2 assigned to p,q,r. Under CRT write A_p for the residue vector (t_p,0,0), and similarly A_q,A_r. The center O is the lift of (h_p−t_p,h_q−t_q,h_r−t_r). After subtracting O the six forbidden classes are
```
±X, ±Y, ±Z,   X=A_p−A_q, Y=A_q−A_r, Z=A_p−A_r.
```
The congruence X+Y=Z is automatic, and each signed class has exactly the designated vanishing prime. Conversely any such triple of classes determines the t_j by reading its three coordinates. This is the literal A₂ signed-difference pattern of three CRT marks, not a statement about a tournament or actual primes.

For a fixed t tuple, choosing the h_j translates the forbidden set arbitrarily. If L_t is the shortest circular arc containing it, the longest empty consecutive prefix has length M−1−L_t (the largest cyclic gap minus one). All positions in that prefix can independently choose some symbol not blocked by any wheel.

## Why the optimal arc lifts to the integers

There is a short feasible arc. Set Z=q, choose X=r m with r m≡q mod p and 0<|m|≤(p−1)/2, and set Y=q−X. The designated vanishing primes and nonvanishing conditions all hold: m is smaller in magnitude than p and q, and Y≡q mod r while Y≡−X mod q. This gives span at most r(p−1)+2q<M/3. So an optimal arc also has length less than M/3.

Unwrap such an optimal arc in one ordinary integer interval. Opposite marked pairs have congruent sums modulo M, and the range of these sums has length less than 2M/3, so the sums are actually equal. The midpoint is either the CRT center O or its opposite half a period away, working modulo M in the real line. The second option is impossible: representatives of X,Y,Z relative to O would all lie within L_t/2 of M/2, so X+Y−Z would be strictly between 0 and M, contradicting its congruence to zero. Thus the midpoint lifts O, and the small signed representatives satisfy X+Y=Z over the integers because |X+Y−Z|≤3L_t/2<M. By symmetry this yields L_t=2 max(|X|,|Y|,|Z|). Conversely an integer triple within the short upper bound gives an arc of at most its signed diameter. Minimizing proves the formula.

At (3,5,7), X=7, Y=3, Z=10 gives span 20. A span below 20 would force |X|=7, |Z|=5 and |Y|=3 or 6 (the option 9 cannot give 5 either); no signed sum works. For an explicit wheel witness take c=1, A=37, so t=(1,3,4), and omit normalized residues (2,2,0). The blocked indices are 84,87,91,97,101,104 modulo 105. At every index 0–83 choose the smallest unblocked level; at 84 none exists. Exhaustive comparison of the shortest circular span over all nonzero t tuples matched the signed integer minimum for all 35 three-prime subsets of {3,5,7,11,13,17,19}.

The [signed-spacing comparison](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md) gives a parallel archive lesson: preserve the signed register before optimizing; absolute separations alone conceal the closing relation. Here closure is exactly the CRT identity X+Y=Z on a short arc.
