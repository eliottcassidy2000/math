# Exact Huffman rounding constant for the packed 1440 witness

In the [optimal nested coloring](https://github.com/eliottcassidy2000/math/blob/ea693a9e4e750187021b010cf94955fb99a0ce32/research/shannon-gilbreath-1440-block-erasure-exact-huffman.md), A~Bin(m,3/4) and J|A=a is uniform on [1,q_a], q_a=2^m(3/2)^a. Let I(j)=-log2 P(J=j). Binary Huffman coding has redundancy tending to
```
log2(1/ln 2) - 1/2 = 0.02876637... bits per entire packet.
```
This determines the remaining constant in the [entropy asymptotics](https://github.com/eliottcassidy2000/math/blob/1fdf39d9a2fc46da97e25ae7898c46cda60b7c74/research/shannon-gilbreath-1440-framing-entropy-constant.md).

## Irrational scale and equidistribution

Write p_b=P(A=b) and b=b(j) for the least b such that j<=q_b. For b>=1 the entire shell has q_b/3 labels. Each label has probability
```
(1/q_b) sum_{r>=0} (2/3)^r p_(b+r).
```
On the central band |b-3m/4|<=2m^(2/3) this is (3+o(1))p_b/q_b, uniformly: consecutive p-ratios are decreasing, start at 1+O(m^(-1/3)), and bound the geometric tail as in the posterior proof. This band carries probability 1-o(1) by binomial concentration and the geometric carry bound. Thus on the band, the shell has mass (1+o(1))p_b and information value
```
I_b = m+b log2(3/2)-log2(p_b)-log2(3)+o(1).
```
The fractional information converges in law to uniform. Indeed, fix any nonzero integer Fourier frequency k and divide the band into consecutive blocks of L shells, with L fixed as m tends to infinity. Within each complete block p_b/p_(first)=1+o(1) and the offset -log2(p_b) changes by o(1), uniformly (by the same p-ratio estimate). The block contribution relative to its binomial mass has magnitude at most |sum_{r=0}^{L-1} e^(2 pi i k r log2(3/2))|/L + o(1). Incomplete end blocks have mass o(1) since max p_b=O(m^(-1/2)). The geometric sum is bounded independently of L, since log2(3/2) is irrational by unique prime factorization. Now let L tend to infinity. This is precisely the Weyl criterion. It permits averaging both bounded functions x and 2^x on the fractional interval, since the endpoints carry no mass in the limit.

## Rounding and Kraft

For a real c let l_c(j)=floor(I(j)+c), positive for all labels for large m. Its Kraft sum is 2^(-c) E[2^{frac(I+c)}], tending to 2^(-c)/ln 2. Its mean minus H(J) tends to c-1/2. With c=c_*+epsilon, c_*=log2(1/ln 2), Kraft's inequality gives an admissible binary prefix code for large m. This bounds the limiting redundancy above by c_*-1/2.

For the lower bound, set lambda=2^c_*. For each j, integer l_c_*(j) minimizes P(J=j)*l + lambda*2^(-l) over nonnegative integers l (compare adjacent lengths; ties allowed). Summing and using Kraft <=1 for any prefix code gives mean >= E[l_c_*]+lambda*(Kraft(l_c_*)-1). The last term tends to zero. This proves the constant without assuming that independently rounding the ideal lengths satisfies Kraft at every finite size.

Combining both constants gives the exact asymptotic optimum prefix storage:
```
m(1/4+(3/4)log2(3)) + (1/2)log2(m)
+ (1/2)log2(2*pi*e*3/16) - log2(3) - 2 log2(3/2)
+ log2(1/ln 2) - 1/2 + o(1).
```
The shell phase is the same irrational-rotation mechanism as a two-base staircase, but here it removes oscillation from the mean: broad binomial uncertainty washes across the fractional dyadic phase. This concerns artificial uniform window words, not prime occurrence or Gilbreath's conjecture.