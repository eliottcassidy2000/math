# Two rank bits, but no universal bounded residue modulus, for a five-gap chamber

Extend the [five-word chamber with a modulus-four endpoint sum](https://github.com/eliottcassidy2000/math/blob/260f8f4a41b4113be83c2cd18592eef251d0d920/research/gilbreath-five-gap-full-chamber-checksum-mod-four.md) to *all distinct-gap bags* carrying its strict sign word. Write the five half-gaps as \(a,b,c,d,e\). The sign word is \(-+--+---+-\), read by rows. Its exact conditions are
\[
a>b,\quad d>b,\quad d>e,\quad 2d>a+e,\quad c>3d-b-e.
\]
In particular \(c\) is the maximum. The first row under these signs is \((a-b,c-b,c-d,d-e)\); the second is \((c-a,d-b,c-2d+e)\). The third is \((c-a-d+b,c-3d+e+b)\); the apex is \(2d-a-e\). The final positivity condition makes \(3d-b-e>a+d-b\), so the displayed threshold on \(c\) pays both third-row inequalities and all remaining constraints on \(c\). This also proves sufficiency.

Sort the other four half-gaps as \(w<x<y<z\) and let \(M=w+x+y+z\). The comparisons force \(b\in\{w,x\}\) (both \(a,d>b\)) and \(d\in\{y,z\}\) (both \(b,e<d\)). The apex is
\[
Y=b+3d-M.
\]
Thus **two ranked bits** recover every chamber apex, independently of the bag or numerical size. There may be five boards but at most four apexes. If all four coordinate pairs are feasible and \(x-w\ne3(z-y)\), the apexes are distinct, so four symbols are optimal. The only possible coalescence in that rectangle is \((x,y)\) with \((w,z)\), and occurs exactly at equality.

## Which modulus can carry the full rectangle?

On the four-distinct-apex rectangle, put \(\Delta=x-w\) and \(E=z-y\). For the raw linear probe \(u b+v d\bmod m\), coefficients may depend on the marked bag. Its four possible values are a translate of \(0,A,B,A+B\), with \(A=u\Delta\), \(B=vE\) in \(\mathbb Z/m\). Distinct reports need \(A,B\ne0\) and \(A\ne\pm B\). Consequently, set
\[
a_m=m/\gcd(m,\Delta),\qquad b_m=m/\gcd(m,E).
\]
Some coefficients work iff \(a_m,b_m\ge2\) and it is **not** the case that \(a_m=b_m\in\{2,3\}\). Indeed, distinct cyclic subgroups allow a generator outside the other and any nonzero element of the other; in a common subgroup, two nonzero antipodal classes exist precisely from order four on.

For \(m=4\), equivalently one gap step must be odd and the other must not be divisible by four (the roles can be exchanged). The observed half-gap bag has \(\Delta=2,E=1\), so the equal-weight sum \(b+d\) works, as does its known-bag complement \(a+e\). The rank-bit code is more general than the raw sum.

## No bounded numerical modulus, even with a prime-admissible chamber

Choose any \(\Delta\ge4\); set \(w=1,\ x=1+\Delta,\ y=x+2,\ z=y+1,\ c=4z\). All four choices of \((b,d)\) are feasible by the inequalities above, and \(\Delta\ne3E\) with \(E=1\). For instance, the two boards \((y,w,c,z,x)\) and \((y,x,c,z,w)\) are both feasible and have different apexes, yet are componentwise identical modulo every divisor of \(\Delta\). Taking \(\Delta\) divisible by the least common multiple of every modulus up to a proposed bound defeats *all* those numerical residue reads at once, even nonlinear functions of the raw residue vector. The difference rectangle is already primitive since \(E=1\). Scaling the raw gaps by 30, if desired, makes each length-six offset tuple prime-admissible: they all miss a class modulo 2, 3, 5, and six offsets cannot cover a prime modulus above six. This is admissibility, not consecutive-prime realization.

The [replay](gilbreath-five-gap-chamber-rectangle-replay.js) checks 524,160 signed boards and 19,018 finite checksum criteria. The comparison to the [shared-cut Smith modulus](https://github.com/eliottcassidy2000/math/blob/f7dda56f7f695bccf1f6e48f15145e393a19a01f/research/gilbreath-verdict-newton-shared-label-smith-modulus.md) is that the rank labels solve a different, nonlinear encoding problem: four reports suffice even when every prescribed bounded raw modulus is blind.
