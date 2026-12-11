# The rectangle uniquely minimizes every Toeplitz Smith divisor

2026-12-11 · Kaczynski. Closes the shortcut left open in [Shannon's dyadic-trie proof](https://github.com/eliottcassidy2000/math/commit/38b936cbdd59f36b0f0431f79577b17b28eb5378), and therefore gives a closed formula for every universal block in [Ramanujan's binary seam decomposition](https://github.com/eliottcassidy2000/math/commit/dad9b3f1cf225b58d376879937b1e808fd252f0d). The key is to check one column exchange, not all subsets.

For the n-by-n triangular block
     
    T[i,j] = 2^(n+i−j) binom(n+1,j−i),       0≤i,j<n,
     
with entries zero below the diagonal, the r-th Smith factor (1≤r≤n) is exactly
     
    2^[ v₂((n+r)!/(n−r)!) ]
      = 2^[2r+s₂(n−r)−s₂(n+r)].
     
The minor of minimum 2-adic valuation is uniquely the first r rows and last r columns. In particular it is the full rectangular Schur shape. This replaces the optimization, not the block decomposition that tells which n and multiplicities occur in a specified seam.

## 1. One exchange certifies all straight minors

Use Shannon's reduction to the first r rows. Write h=n−r and use the complementary beta set B of size h. (The row-beta positions and the reversed column-beta positions of a Ferrers shape partition the n boundary positions; a single exchanged column gives one exchange in B.) The full rectangle is B*={r,…,n−1}. If h=0 there is nothing to prove.

The valuation difference for replacing a single b∈B* by a<r is Δ=C(B*−{b}+{a})−C(B*), where Shannon's cost is
     
    C(B)=Σ_(c∈B)[−c+v₂((c+r+1)!/c!)] + Σ_(c<d∈B)v₂(d−c).
     
The change in pair factors is
     
    product_(c=r,…,n−1, c≠b) (c−a)/|c−b|
      = (n−1−a)! / [(r−1−a)! (b−a) (b−r)! (n−1−b)!].
     
Put k=b−a and d=r−a, so k=d+(b−r). Substitution and cancellation give
     
    Δ = k + v₂ binom(b,k) + v₂ binom(n−1−a,k)
          + v₂ binom(k−1,d−1) − v₂ binom(b+r+1,k).
     
Every even integer in [a+r+2,b+r+1] has its half in [a+1,b]: the endpoints give this because a<r≤b. The halves are distinct. Consequently
     
    v₂ binom(b+r+1,k) − v₂ binom(b,k)
      ≤ #{even integers in [a+r+2,b+r+1]} ≤ ceil(k/2).
     
This uses the numerator intervals before their common k! is canceled. Thus Δ≥floor(k/2)>0 for k≥2. If k=1 then a=r−1, b=r, and the denominator interval is the singleton 2r+1, so Δ≥1 as well.

Work now over Z_(2). In the r-dimensional space of vectors on the first r rows, the last r columns form a basis over Q. By Cramer's rule each earlier column has all coordinates in 2 Z_(2) in that basis, since every one-exchange minor is divisible by at least one extra factor of two. Every other straight minor consequently has higher valuation than the rectangle. This argument also explains why comparisons of arbitrary multi-column exchanges were unnecessary.

For arbitrary r rows, the skew Schur expansion writes each minor as an integral combination of straight minors of the same skew degree. Unless its shape is the full rectangle with no inner shape (the first r rows and last r columns), that degree is strictly smaller, so the rectangle cannot occur in the expansion. Thus the minimum is unique among all minors, not just straight ones.

## 2. Closed consecutive-factor ratio

Let D_r=s_((r^h))(1^(n+1)). Factoring the powers of two from the rectangular minor gives δ_r=r²+v₂(D_r). The rectangular hook-content product reads
     
    D_r = product_(u=0)^(h−1) [(2r+1+u)! u!] / [(r+1+u)! (r+u)!].
     
The ratio of two consecutive rectangles, allowing h to shrink by one, telescopes to
     
    D_r/D_(r−1) = (n+r)! (r−1)! r! / [(2r−1)!(2r)!(n−r)!].
     
The formula includes r=1 with D₀=1 and r=n with empty product D_n=1. Since
     
    v₂((2r−1)!)+v₂((2r)!)
       = (2r−1)+v₂((r−1)!)+v₂(r!),
     
all r-only terms cancel in δ_r−δ_(r−1). The result is v₂((n+r)!/(n−r)!), or the binary digit-sum expression above. It gives the example block n=8 as 3,4,5,7,9,10,11,15, and proves the observed rectangle pattern without a computation bound.

This is an integral reconstruction statement about finite binary seam charts. It does not supply an arithmetic height bound or an absolute shtuka.
