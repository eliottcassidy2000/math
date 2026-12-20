# Two missing staircase rows spread the parity defect across every residue

The [one-row-short law](https://github.com/eliottcassidy2000/math/blob/cc869a1404141e1b94e5db8d5dc834350077b9f8/research/gilbreath-opposite-star-joint-parity-dyadic-cutoff.md) has a defect on just two distance residues. At two rows short, with dyadic b≥4 and m=b−2, **all** residues carry a joint defect even though both marginals remain fair. For 0≤r<b define ε(r)=+1 if r=0 or b/2<r<b, and −1 otherwise. Then
```
Pr(D=r mod b, R=s mod 2) = 1/(2b) + (−1)^s ε(r) b/2^(b+1).
TV from uniform = b²/2^(b+1).
```
Proof: Work in the cyclic group ring Z[z]/(z^b−1). The signed count polynomial after including m rows is A_m=∏_(j=1)^m(1−z^j). For m≥b/2 it vanishes at even frequencies, i.e. its coefficients satisfy a(r+b/2)=−a(r). The one-missing-row formula gives A_(b−1)=(b/2)(1−z^(b/2)). Since A_(b−1)=(1−z^(−1))A_(b−2), its coefficients satisfy a(r)−a(r+1)=(b/2)(1[r=0]−1[r=b/2]); antiperiodicity fixes a uniquely as (b/4)ε(r). The unsigned residue counts are already uniform, so dividing the signed counts into the two parity classes proves the cell probabilities and summing absolute deviations gives TV.

More generally, for k missing rows with 1≤k≤b/2, undoing each additional row is one discrete summation on the antiperiodic register. For step length j∈{1,…,k−1}, solve (1−z^(−j)) B=A on the subspace of antiperiodic vectors. The operator is invertible there over Q: all its Fourier frequencies are odd and none has ζ^(aj)=1 for j<b. This gives an exact recurrence rather than re-enumerating staircase states. It concerns uniform interval states, not uniform geodesics or actual prime runs.