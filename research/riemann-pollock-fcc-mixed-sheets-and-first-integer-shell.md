# Pollock's mixed FCC sheets remove the dyadic gate, not the integer gap

Use the [Petersen four-slot Hadamard chart](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/research/pollock-petersen-two-rails-fixed-height-square-root-dyadic.md), the [all-even Fricke analysis](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/05-knowledge/results/cauchy_pollock_fixed_sum_fricke_norm_split_20261211.md), and the [cubic solid-parity dictionary](https://github.com/eliottcassidy2000/math/blob/39d5accac06dc7b2dc36bd88bbe35eaf621f8695/research/riemann-cubic-parity-petersen-odd-even-metagraph.md). These distinguish the four FCC parity sheets. Keeping all four makes a sharp difference to the actual sum equation.

Put F(u)=(u³−u)/6 and fix four integer indices summing to 4m. The Hadamard coordinates X,Y,Z belong to the FCC lattice X+Y+Z even, and the four indices are m+(±X±Y±Z)/2 with sign product +. The defect is
```
D = sum F(u_i) − 4F(m) = [m(X²+Y²+Z²)+XYZ]/2.
```
The four sheets are 000,110,101,011. The nonzero sheets are interchanged by coordinate rotation; they are not more versions of the 000 sheet.

## Each nonzero sheet gives the full dyadic image, with exactly uniform density

In the sheet 110 fix any odd X,Y and put Z=2t. Then
```
D = m(X²+Y²)/2 + XYt + 2mt².
```
Its difference at t,t' is (t−t') times XY+2m(t+t'), always odd in the second factor. Thus this map is a permutation modulo every power of two, independently of the fixed X,Y or of m. Each other nonzero sheet follows by rotation. In particular the pushforward of normalized uniform measure on each mixed 2-adic sheet is uniform, not just supported everywhere. The combined mixed sheets have weight 3/4 in the FCC lattice. The restrictions on the all-even sheet therefore cannot be used as restrictions on the whole physical lattice.

There is also a literal positive-window version. Set X=Y=1, Z=2t; the indices are (m+1+t,m−t,m−t,m−1+t). All are at least 1 exactly for 2−m≤t≤m−1. Hence for every dyadic modulus M≤2m−2 this one mixed rail already supplies every target residue using four nonnegative tetrahedral summands, with the same index sum. If all four summands must be positive, replace the interval by 3−m≤t≤m−2 and use M≤2m−4. A fixed fifth summand shifts the entire residue image. This does not improve the archived five-term square-root height bound, which uses a different pairing chart.

For each odd prime the all-even sheet already supplies every local defect, by the cited nonsingular Fricke calculation (for primes dividing m use the unit derivative of the product term). In combination, for a fixed m every D is attainable over every Z_p in the full FCC chart. This statement is local only; it does not make the resulting 2-adic and odd-prime indices agree as small positive integers.

## Exact early positive shell: all but five defects are absent

For m≥3 and actual indices u_i≥1, the possible D in [0,4m) are **exactly** 0,m,2m,3m−1,3m+1. Indeed
```
6D = sum (u_i−m)²(u_i+2m),
sum (u_i−m)² = X²+Y²+Z² = Q.
```
If Q is nonzero, then D>mQ/3. Thus Q<12 in this interval. The possible FCC squared norms are 0,2,4,6,8,10. Norms 0,2,4,8,10 give defects 0,m,2m,4m,5m respectively, since the coordinate product vanishes. Norm 6 is a signed permutation of (2,1,1), giving exactly 3m±1. Explicit triples (0,0,0),(1,1,0),(2,0,0),(1,1,±2) realize the five surviving values and give u_i≥1 for m≥3. This classifies all lattice sheets, not just the pair planes. For example D=m+1 is everywhere locally soluble but cannot occur in this exact positive four-slot window. A fixed fifth just translates the gap; a proof of Pollock must move that slot or the total index sum, rather than make a finer parity test of the same shell.

No Fermat-prime compositeness or unrestricted Pollock assertion is implied. [Brady's seven-octahedral theorem](https://doi.org/10.1112/jlms/jdv061) is a separate asymptotic result, not a consequence of this shell calculation.
