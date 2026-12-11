# Lag 48 has exact Frobenius gaps at both ends of its bit-count support

Use [Gauss's four marked return types](gauss_rule30_lag48_weighted_three_state_return_20261211.md)
and measure time in half-ticks \(N\). Their length/ones vectors
are \(A=(3,2), B=(18,21), C=(19,18), D=(22,25)\).
At a fixed large \(N\), write \(k\) for the observed number of ones.
The lower and upper integer defects are
\[
 E=3k-2N,\qquad F=7N-6k.
\]
Every sufficiently large \(N\) has **no holes anywhere** in the
support with \(E\ge147\) and \(F\ge96\). Both constants are sharp
for uniform eventual support. The exact holes at either bounded
edge are governed by the following two small numerical semigroups.

**Lower edge.** \(E\) counts the non-\(A\) types with weights
\(27,16,31\), so it must be in \(\langle16,27,31\rangle\).
For a fixed \(E\) this is sufficient at all sufficiently large
\(N\) with \(E\equiv -2N\bmod3\): choose the non-\(A\) returns,
then fill the remaining time with \(A\). Any representation
of \(E\) fixes the length modulo 3 by the definition of \(E\).
The least semigroup elements by residue modulo 16 are
\[
0,81,162,147,116,85,54,135,120,89,58,27,108,93,62,31.
\]
Hence the last lower-edge gap is 146.

**Upper edge.** \(F\) counts the non-\(B\) types with weights
\(9,25,4\). Their half-time lengths are \(3,19,22\).
For a fixed \(F\), the test is therefore a simultaneous
semigroup test with the three vectors \((3,9),(19,25),(22,4)\)
and length retained modulo 18. Adding nine copies of \((22,4)\)
preserves that length phase and adds 36 to \(F\).
For each phase \(a=N\bmod18\) compute the least \(F\) in each
displacement residue modulo 36 by shortest paths, with edge
costs \(9,25,4\). All six compatible residues (\(F\equiv a\bmod6\))
are reached. The last excluded \(F\), for phases \(0,\ldots,17\), is
\[
78,73,68,87,82,77,66,91,86,75,70,95,60,79,74,69,64,83.
\]
The global worst phase is 11, with gap 95. For any fixed \(F\)
that passes, fill the remaining sufficiently large length
with \(B\).

**Why the middle has no other holes.** The lattice of the four
return vectors is all of \(\mathbb Z^2\), because two minors
of size 27 and 16 are coprime. Thus the images of \(C,D\)
generate the finite quotient by \(\mathbb ZA+\mathbb ZB\).
Choose in each coset a nonnegative combination of \(C,D\)
(in a finite group, nonnegative powers also give inverses).
Subtracting that finite representative from any \((N,k)\)
in the coset gives an integral combination of \(A,B\).
If both \(E,F\) exceed a fixed absolute constant, the two
coefficients are nonnegative: the linear form \(E\) is positive
on \(B\) and zero on \(A\), while \(F\) is positive on \(A\) and
zero on \(B\). If either defect is below that fixed constant,
the preceding bounded-edge tests apply, uniformly over the
finite list of deviations. The lower and upper gaps recur
in their compatible time phases for arbitrarily large \(N\).

For reproducibility the residue minima are calculated by
initializing distance zero at the origin, infinity elsewhere,
and relaxing the displayed nonnegative residue edges until
stable. The upper graph has only \(18\cdot36\) possible vertices.
These are exact marked-return support results, not a claim
about the unrestricted physical strip's endpoint statistics.

## Exact onset of the stable phase clock

Euler's seven-trial normal form makes the eventual statement
sharp in time as well. Replace \(7C\) by \(19A+3B+D\) and
\(27D\) by \(12A+31B\), both literal length/ones identities.
Thus one may take \(0\le c\le6\) and \(0\le d\le26\).
For each \(c\), the only possibility for \(d\) is
\[
 d\equiv 4(22E-c)\pmod{27},\qquad 0\le d<27.
\]
The remaining nonnegativity tests are
\(F\ge25c+4d,\quad E\ge16c+31d\).
The first extreme-ray budget is automatically divisible by 9
if the second is divisible by 27, since \(F\equiv E\bmod9\).

These normalized defects are at most 254 in \(F\) and 902
in \(E\). The one-sided tests above therefore leave only
\(96\le F<254,\ 147\le E<902\) to check for holes away from
the bounded fringes. The replay finds 350 such holes, with
unique latest one \((N,k;F,E)=(554,629;104,779)\).
At \(N\ge555\), for \(E\le146\) the other budget is \(F>254\).
For \(F\le95\), every feasible high-edge representation uses
at most \((31/4)F<737\) units of \(E\), whereas actual \(E\ge785\).
Thus both fringes are one-sided by then. The counts of all holes
are exactly \(31,35,36,32,33,37\) by \(N\bmod6\) starting at
\(N=555\), and not starting at 554 (which has 37 rather than 36).
This improves the sufficient onset 587 without changing the
six phase values.

~~~js
const mod=(a,m)=>(a%m+m)%m;
function attained(F,E){
 for(let c=0;c<7;c++){
   const d=mod(4*(22*E-c),27);
   if(F>=25*c+4*d&&E>=16*c+31*d)return true;
 }
 return false;
}
let holes=0,last=[];
for(let F=96;F<254;F++)for(let E=147;E<902;E++){
 if((F-E)%9!==0||attained(F,E))continue;
 holes++;
 const t=[(F+2*E)/3,(7*E+2*F)/9,F,E];
 if(t[0]>(last[0]??-1))last=t;
}
if(holes!==350||last.join()!=="554,629,104,779")throw Error("interior");
for(let N=554;N<573;N++){
 let h=0;
 for(let k=Math.ceil(2*N/3);k<=Math.floor(7*N/6);k++)
   if(!attained(7*N-6*k,3*k-2*N))h++;
 if(h!==(N===554?37:[31,35,36,32,33,37][N%6]))throw Error("phase");
}
~~~
