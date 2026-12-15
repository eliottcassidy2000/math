# Exact trace Smith factors for a higher monomial tail

Over a characteristic-zero DVR let A=R[x]/(x^a+T x^b), where T≠0 and 1≤b<a. Set d=a−b. The trace pairing is the perfect top-coefficient pairing times multiplication by J=a x^(a−1)+b T x^(b−1), so the two have the same Smith factors. The [tail b=1 comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/13d08c8eebec422dbc6be7f90437a68d46922617/notes/project11-mixed-prime-parameter-jacobian-excess-ideal.md) extends to an exact higher-tail profile.

For j≥1, multiply J by x^j and apply x^a=−T x^b once to the first term. This yields −d T x^(b+j−1). For 1≤j≤d those are independent named positions from b through a−1. For j>d, further reductions drop the exponent by d, and the resulting column is a power of −T times an earlier column. Subtract it. The only column retained from j=0 is bT in row b−1 and a in row a−1.

Thus, up to unit changes and permutations, the matrix is a 2×2 block with rows (bT,0), (a,−dT), plus d−1 scalar entries −dT and b−1 zeros. Write s=v(T), E=v(a), B=v(b) and D=v(d). The finite Smith exponents, unordered, are
`h, B+D+2s−h, and d−1 copies of D+s`, where `h=min(B+s,E,D+s)`. There are b−1 infinite exponents. In particular, the determinant vanishes when b>1, but the surviving named reads have a sharp nontrivial precision profile. For a=5,b=2,T=9 over Z₃ they are 0,3,3,5 plus one infinite exponent. This is a finite specialization, not a statement that the released box uses this tail.
