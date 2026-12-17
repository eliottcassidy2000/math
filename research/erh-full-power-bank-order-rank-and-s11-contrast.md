# A full prime-power bank can miss two different element orders

**Exact finite group result.** Euler's [power-incidence criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/84cff9e207dd448e024f0bc9be302fd55436b28f/research/erh-power-eigen-contrasts-and-pole-free-class-packets.md) detects the trivial-density logarithmic terms. Shannon's [squarefree rank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3499ea534b1aa1a17f99075784bfb930faf5c58a/research/erh-frobenius-power-pole-cancellation-support-rank.md) answers what a squarefree bank can read. Here we allow **all powers**, restrict to functions of element order, and still find a missing direction across two distinct orders. This does not describe the actual zeros of any Hecke or Artin function.

## 1. Explicit threshold in symmetric groups

In S_11 use the order function f = 4·1_{24} − 3·1_{18}. The only cycle types of those orders are (8,3) and (9,2). Their uniform probabilities are 1/24 and 1/18, so E f=0. Both orders are maximal under divisibility and have prime support {2,3}. For every j≥1 the identity is pointwise:
    
    f(g^j) = 1_{gcd(j,6)=1} f(g).

Indeed a power cannot make either order from a strict multiple, and it preserves both orders exactly for the same j. Thus every power mean vanishes, though the contrast is between different orders and is not a Fourier oscillation inside a rational packet. The second moment is 7/6. A joint read f(g^j)f(g^k) has mean 7/6 when both exponents are coprime to 6 and zero otherwise. A single two-prime-support maximal-order indicator would not work, since its mean is positive.

There are 20 realized orders in S_11. The full bank has rank 19 on order functions and f spans its kernel. It has full column rank for all S_n, n<11. The cycle-partition replay below checks this, without enumerating permutations.

## 2. Exact rank decomposition by prime support

Let D be the set of realized orders in G; it is a divisor ideal. Write an order as the vector of its prime exponents. On distributions on orders, the pushforward T_p by the p-th power decreases just its p-coordinate, clamped at zero. For each factor use the integral basis e_0, b_i=e_i−e_{i−1} (i>0). On this basis T_p fixes e_0 and lowers b_i to b_{i−1} for i>1, killing b_1. Thus T_p^{a_p} is the projection onto e_0, where a_p=v_p(exp G). Tensor these projections and their complements to split the entire row span into blocks R defined by the support of the positive b-indices. The initial vector in block R has coefficient

    c_R(i) = Prob(v_p(ord g) ≥ i_p simultaneously for p in R),  all i_p≥1.

This follows by expanding e_v=e_0+b_1+...+b_v. The full row rank is the sum over R of the ranks of the matrices with row j, column i and entry c_R(i+j), with j≥0 and zero off the realized board. Indeed all shifts are powers of the lowering maps; the support projections themselves are linear combinations of such powers. For empty R the rank is one. This decomposition uses named support, not independence of the exponents.

If there is a unique componentwise maximal i in a nonempty board, the rank is the full size of the board. For every position h choose shift i_max−h. Its leading term is at h with nonzero coefficient c_R(i_max); every other term has strictly smaller total exponent. Those shifts are triangular. In S_11 the only multi-maximal board is R={2,3}. It has points (1,1),(2,1),(3,1),(1,2). The initial row and its first two shifts in the 2-direction are independent; the 3-direction shift is a multiple of the last. The deficiency is exactly one. To see the boards without counting permutations, an order m is realized in S_n iff the sum of its maximal prime powers is ≤n. Splitting a cycle length into its coprime prime-power factors does not increase the sum, and separate cycles attain it.

## 3. Classify the corresponding scalar power filters

Fix a set R of primes of exp G. The order functions obeying f(g^j)=1_{gcd(j,prod R)=1} f(g) form a space indexed by the maximal realized R-parts of **full support** R. Invariance under all primes outside R first makes f a function of the R-part. For p in R, the image of the lowering map forces f to vanish off the maxima, and also where a coordinate is zero. Conversely a full-support maximum cannot be reached by lowering any coordinate. Among these filters, the zero-mean ones obey exactly one weighted linear constraint if the space is nonzero. The weights are the counts of elements with the corresponding R-part, not subgroup counts.

In the Chebotarev notation of Euler's note, this gives the exact first-prime extraction for Re(s)>1:
    
    Σ_p f(Frob_p) p^(−s) =
      Σ_{gcd(j,6)=1} μ(j) F_f(js)/j

for the S_11 contrast, with unramified prime sums. The elementary Möbius convolution is simply restricted to integers coprime to 6. This removes the trivial density contributions, not unmatched nontrivial zeros and not a proof of GRH.

## Exact replay

```python
from collections import Counter
from fractions import Fraction
from math import factorial, gcd, lcm, prod

def partitions(n, low=1):
    if n == 0:
        yield ()
    for j in range(low, n+1):
        for t in partitions(n-j, j):
            yield (j,)+t

def loads(n):
    w = Counter()
    for t in partitions(n):
        c=Counter(t)
        w[lcm(*t)] += factorial(n)//prod(j**a*factorial(a) for j,a in c.items())
    assert sum(w.values())==factorial(n)
    return w

def rank(A):
    B=[list(map(Fraction,row)) for row in A]
    i=0
    for j in range(len(B[0])):
        k=next((k for k in range(i,len(B)) if B[k][j]),None)
        if k is None:
            continue
        B[i],B[k]=B[k],B[i]
        for k in range(i+1,len(B)):
            if B[k][j]:
                q=B[k][j]/B[i][j]
                B[k]=[a-q*b for a,b in zip(B[k],B[i])]
        i+=1
        if i==len(B):
            break
    return i

for n in range(1,12):
    w=loads(n)
    D=sorted(w)
    N=lcm(*D)
    bank=[k for k in range(1,N+1) if N%k==0]
    rows=[]
    for k in bank:
        p=Counter()
        for m,wgt in w.items():
            p[m//gcd(m,k)]+=wgt
        rows.append([p[m] for m in D])
    d=rank(rows)
    assert d == len(D) - (n==11)
    if n==11:
        f=[4*(m==24)-3*(m==18) for m in D]
        assert all(sum(x*y for x,y in zip(f,row))==0 for row in rows)
        assert Fraction(sum(w[m]*x*x for m,x in zip(D,f)),factorial(n))==Fraction(7,6)
        assert all(all(4*(m//gcd(m,k)==24)-3*(m//gcd(m,k)==18)
                       == (gcd(k,6)==1)*x for m,x in zip(D,f))
                   for k in bank)
        print(D,d)

```

The row ranks at n=1,...,11 are 1,2,3,4,6,6,9,11,14,16,19.
