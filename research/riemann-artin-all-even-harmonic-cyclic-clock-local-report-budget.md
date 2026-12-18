# Local report budget of every even-harmonic cyclic clock

For the spectrum {0,1,…,2r}, take the [atom-minimal cyclic clock](riemann-artin-named-progression-optimal-atom-count-hexagonal-codes.md) on M=3r²+3r+1 atoms j↦(j,cj) mod M, c=3r+1, with equal weights. The [seven-atom local report result](https://github.com/eliottcassidy2000/abstract-structures/blob/c14b7e23ce506280117bdd4e6ef7abaa3b358e22/abstract-concepts/artin-seven-atom-linear-rigidity-and-report-budget.md) generalizes, but extra harmonics introduce literal redundancy:

* The full bank has 6r²+3r complex reports (one per conjugate pair).
* Exactly **9r** reports are individually indispensable. Every other report can individually be removed.
* The least local bank contains **3(M−1)/2** complex reports. In every nonzero residue class modulo conjugacy, keep any three reports. A class of size three gives no choice; a class of size four can lose any one of its reports. Local leakage controls distance to the translated cyclic clock linearly.

All claims of indispensability and minimality are for **linear noise rigidity** near this cyclic design, not a global classification or a claim about exact local uniqueness in a rank-deficient bank.

## Three versus four lifts

Let H_r be the frequency hexagon defined by max(|a|,|b|,|a−b|)≤r. Reduction (a,b)↦a+cb mod M maps H_r bijectively to residues (its size is M; two different lifts would differ by a kernel point of norm ≤2r, which the lattice proof excludes). Take basis U=(2r+1,r), V=(r+1,2r+1) of the kernel. The rotation (a,b)↦(a−b,a) sends U to V and V to V−U, preserving both the hexagon and the kernel. Hence rotate any nonzero H_r representative into 0≤b≤a≤r.

In this wedge the original lift and (a,b)−U always lie in H_(2r). The translate (a,b)−V lies there exactly when b>0, and (a,b)−(U−V) lies there exactly when a>b. These tests are the three defining hex inequalities. Thus there are at least three lifts, and there are at least four for strict interior of the wedge. The six boundary rays contain 6r nonzero points in H_r and the open wedges contain 3r(r−1). Counting these lifts plus the origin gives exactly 1+3·6r+4·3r(r−1)=|H_(2r)|. No other lifts exist. Any three lifts of a class are affinely independent: inspect the four offsets 0,−U,−V,−(U−V) in the U,V basis.

## Linearization and exact local consequences

In angular phase units, vary each mass by dw_j and each position by (dx_j,dy_j). At a report indexed by (a,b), its first variation is
```
Σ_j exp(2π i (a+cb)j/M) [dw_j + (i/M)(a dx_j+b dy_j)].
```
Fix total mass and the two overall translations (zero constant Fourier mode in the three real sequences). Then each nonzero Fourier residue, counted once together with its conjugate, carries three complex unknowns. Every report in that class has a row proportional after common column scalings to (1,a,b). Any three lift rows are invertible. With exactly three retained reports per class, the full real derivative is square and nonsingular, so the inverse function theorem supplies local coordinates and linear noise rigidity. The weights remain positive locally since their baseline is 1/M. If a class keeps fewer than three reports, its truncated Fourier block has a nonzero kernel. Choose a nonzero real perturbation using that block and its conjugate. This perturbation is not a translation. Along the corresponding straight perturbation of the clock, every retained report is quadratic in the step size while the distance to the translated clock is linear. Hence no linear noise bound can hold. Conversely a bank with three or more reports in every class contains an invertible three-per-class bank. Exact local uniqueness when a derivative block is deficient remains open.

This uses the [Fano-probe archive](https://github.com/eliottcassidy2000/abstract-structures/blob/da6b66adf79a1f37bf40a00b73103b34a77f19b2/abstract-concepts/witt-homometric-triangle-fano-noise-frontier.md) distinction between read labels and their conjugates, and the [marked halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) separation of shared modes from the names inside each mode. Direct integer replay for r=1,…,15 confirmed every class count and rank. These are finite clock measurements, not Artin spectral bounds.
