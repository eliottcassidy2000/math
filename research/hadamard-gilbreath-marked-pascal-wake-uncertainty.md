# Sharp marked Pascal wake uncertainty

Follow the [arbitrary verified prefix and one-break Pascal wake](gilbreath-arbitrary-verified-prefix-one-break-pascal-wake.md) and the [exact carry and Rule 90 transport](hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md). Unlike a prime tuple assertion, this is a finite theorem for a marked binary pulse tape. It also quantifies equal-height large omitted jumps on top of a bounded integer background.

## The statement

On a tape of length 2^K let U be a nonempty set of sites containing equal-height pulses. Let r be the earliest pulse (binary index), and put z=K−popcount(r). Walsh terminology is not needed: Lucas's theorem gives the exact large-height left wall as the binary Pascal transform

```
W(t) = XOR over s subset-of t of 1[s in U],  0≤t<2^K.
```

Write V for the support of W. Then

```
|U|·|V| ≥ 2^z.
```

Equality holds precisely for U={r union A : A subset-of J}, where J is any subset of the zero positions of r. Then V consists of all t containing r and avoiding J. In particular the only way to hide the marked wake everywhere except its first hit uses 2^z equal-height pulses; they occur at every supermask of r. With only B pulses at least ceil(2^z/B) wall sites stay hot. At fixed r, there are 2^z equality cases; across all first positions there are 3^K, by assigning each bit to r, J, or neither. In particular K=3 gives a literal ternary 27 in the *equality atlas*, not a claim about prime gaps.

## Proof

First assume the input value at zero is one. Let the two high-bit halves of the input be a,b, and Z be the lower-dimensional transform. The output halves are Za and Z(a+b). Put A=wt(a), B=wt(b), C=wt(a+b), and D=2^(K−1).

If b(0)=0, then both a and a+b are anchored at zero, so induction gives output weight at least D/A+D/C; multiplication by A+B gives at least 2D since both A,C≤A+B. Equality requires B=0 and a itself extremal.

If b(0)=1, then induction applies to a and b. Since Zb=Za+Z(a+b), the output weight is at least max(wt(Za),wt(Zb))≥max(D/A,D/B). Multiplication by A+B again gives 2D or more. Equality requires A=B and a+b=0: the lower bound wt(Za)≥D/A now already equals the entire extremal output weight, forcing the second output half to vanish. The transform is invertible, so a=b. Induction says the equality input is the entire family of subsets of a set J: each new bit either doubles the input or leaves it confined to the first half.

For general r, take only output coordinates containing r. Bundle input coordinates that agree on the zero positions of r by XOR. The bundled tape has value one at zero, since among submasks of r the only input pulse is r itself. Its Pascal transform is exactly the restricted output, and bundling cannot increase input Hamming weight. The previous result proves 2^z. At equality, the output vanishes outside the supermasks of r. The inverse transform is the same Pascal transform modulo two and preserves support on supermasks, so every input pulse also contains r. The anchored classification now applies literally without bundles.

For integer first differences of the form G·1_U + e, |e_i|≤M, the absolute-difference rows are within 2^t M entrywise of the rows of the pure tape at depth t. This follows from ||a−b|−|c−d||≤|a−c|+|b−d|. On the pure binary alphabet {0,G}, absolute difference is scaled XOR, so W(t)=1 is equivalent to first value G+O(2^t M) rather than O(2^t M). For t<2^K, taking G sufficiently large cleanly separates the classes. The statement does not require or assert the existence of many prescribed equal-sized omitted-prime jumps in an actual prime sequence.

Exhaustive replay through K=4: 65,808 nonempty tapes; equality counts 3, 9, 27, 81.
