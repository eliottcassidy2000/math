# The second-highest dyadic wedge Smith digit has multiplicity k−4

2026-12-11. Let B be the raw top-bit matrix at modulus 2^k on labels 2,…,2^(k−1)−1, and k≥4. The number of its Smith factors of 2-adic valuation exactly **k−2** is **k−4**. Together with [Hardy's top-digit theorem](hardy_dyadic_wedge_top_two_primary_smith_digit_20261211.md), the first two multiplicities from the top are k−3 and k−4, respectively. The second residual form has a concrete support: it is constant on valuation-shell pairs, with coefficient 1 at shell sums k−3 and k−4, and zero elsewhere, after restriction to the radical of the leading bit.

## 1. Work on the radical of the first inverse bit

Use Hardy's signed matrix S, shell-constant matrix C and conductor projection columns X_t. Let A=2^(k−1) B⁻¹, an integral matrix over the 2-adics by the top-digit theorem. In his notation

    A = −2^k (S⁻¹ + X C Xᵀ)

restricted to labels other than 1 (label 0 was already omitted). Let L=ker(A mod 2). On L define the residual form by taking integral lifts x,y and reducing xᵀAy/2 modulo 2. This is well-defined because every lift of a vector in L pairs evenly with all vectors. Choosing a complement to L with nonsingular mod-2 form, and eliminating it, does not change this residual form: both off-diagonal blocks are even, so their Schur correction vanishes modulo 4. Thus the rank of the residual form is the number of Smith valuations one in A, equivalently valuation k−2 in B.

Hardy's mod-2 expression shows that L is the orthogonal complement of the independent nested unit-shell indicators u_1,…,u_(k−3). In particular every element of L has even sum on the unit shell, because u_(k−3) is its all-ones indicator.

## 2. The shell-constant correction disappears on this radical

Write Y_t=2^(t+1)X_t for t≤k−3 and Y_(k−2)=2^(k−2)X_(k−2). For t=1,…,k−3, Y_t reduces to u_t; the last Y reduces to the unit-shell all-ones indicator (the conductor-four projection is the average in powers-of-five coordinates). The column with index 0 need not vanish against L.

Consider terms in 2^k X C Xᵀ modulo 4. A term with odd coefficient has both its indices between 1 and k−3, by the same exponent check as the top-digit theorem. Such a term pairs to zero modulo 4 on lifts from L, since each of its two factors is even. Every term with coefficient 2 has at least one index from 1,…,k−2: the (0,0) term is divisible by 4 for k≥4. Such terms also pair to zero modulo 4 on L. This accounts for the whole correction, including the negative tie C_(s,t)=2 when s+t=k−1.

## 3. Only primitive conductors 8 and 16 remain

The denominator bounds for S⁻¹ in the top-digit theorem give depth at most k−2 at conductor 4 and at every primitive conductor 2^p with p≥5. Those parts vanish from 2^k S⁻¹ modulo 4. The remaining two conductor contributions are as follows; shell t has n_t=2^(k−t−2) labels.

- At conductor 8, the real primitive odd character has sign coefficient +1. On shell pairs i+j=k−3 the signed matrix on this component is the outer product of the two pullbacks of that character (with signs for the chosen representatives). Its inverse between those image lines has entries ±1/(n_i n_j)=±2^(−(k−1)). Thus its contribution modulo 4 after scaling is the constant 2 on these shell pairs.
- At conductor 16, in the positive odd representatives 1,3,5,7 the sign matrix has rows (1,1,1,1), (1,−1,−1,1), (1,−1,−1,1), (1,1,1,1). Its two-dimensional image consists of vectors constant on {1,7} and {3,5}; this is the primitive odd space. In these two indicator coordinates its matrix is twice the 2×2 Hadamard matrix. Its inverse on the image, extended by zero on the orthogonal complement, has entries ±1/8 (average over each pair when projecting the input). Between shells i+j=k−4, signed repetition adds n_i/4 and n_j/4 copies; the inverse entry is therefore ±1/[8(n_i/4)(n_j/4)]=±2^(−(k−1)). Again the scaled mod-4 contribution is the constant 2, this time on shell pairs with sum k−4.

After dividing by 2, terms touching the unit shell vanish on L, since their unit-shell indicator pairs to zero. Every even-valuation-shell coordinate (that is, a label divisible by 2) is unrestricted in L. Among the positive shell indices only 1,…,k−4 can now contribute. Their shell-sum map is onto, because all these shells are nonempty. On those k−4 sums the matrix has ones at i+j=k−3 and i+j=k−4. This is a reversal plus one adjacent anti-diagonal; reversing the column order makes it triangular with all diagonal entries one. The residual rank is k−4. At k=4 the shell list is empty, and the same reasoning gives zero.

## Finite replay

The following integer check needs no rational inverse. It diagonalizes the raw matrix modulo 2^k with pivots in increasing valuation order. The trailing column operations need not be explicitly stored after each pivot because its column is removed.

```python
def histogram(k):
    mask = (1 << k)-1
    vals = list(range(2, 1 << (k-1)))
    A = [[(i*j >> (k-1)) & 1 for j in vals] for i in vals]
    n, b = len(A), 0
    out = []
    for v in range(k):
        first = b
        while b < n:
            pivot = next(((i,j) for i in range(b,n) for j in range(b,n)
                          if A[i][j] & (1<<v)), None)
            if pivot is None:
                break
            i,j = pivot
            A[i],A[b] = A[b],A[i]
            for r in range(b,n):
                A[r][j],A[r][b] = A[r][b],A[r][j]
            inv = pow(A[b][b]>>v, -1, 1<<k)
            for i in range(b+1,n):
                f = ((A[i][b]>>v)*inv)&mask
                if f:
                    for j in range(b+1,n):
                        A[i][j] = (A[i][j]-f*A[b][j])&mask
            b += 1
        out.append(b-first)
    assert b == n and out[-2:] == [k-4,k-3]
    return out

for k in range(4,11):
    print(k,histogram(k))
```
