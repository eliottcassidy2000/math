
## Why 18 sits between 6 and 36

Take the [Moore midpoint](AXES.md#where-18-and-36-enter) $m_n=(t(n)+d(n))/2=T_n$. It is also the triangular number at the meeting of the polygonal and simplex families. The quadratic orbit gives an exact law for **every** $n\ge2$,
$$
 \boxed{m_{n^2-1}=\frac{(n^2-1)n^2}{2}=n(n-1)m_n=u\,m_n}.
$$
The multiplier is exactly the weight of the moving Fibonacci diagonal. The same identity gives a product path from $m_n$ to $m_{n^2-1}$ through $nm_n$ or $(n-1)m_n$. Two conditions coincide at a unique integer $n\ge2$,
$$
 m_n-u=\frac{n(3-n)}2,\qquad t(n^2-1)-n\,t(n)=n-3.
$$
Thus only at **3** does the midpoint square, and only there does the first multiplication by $n$ already put the dilated gap at the final gap. This explains why the old [linear and quadratic midpoint computations](../moore_3_5_15_interpolation_hinge_spc_20261208.md) meet the [two-seed product paths](SEEDS.md).

| Starting index $n$ | Old midpoint | Multiply by $n$ first | Multiply by $n-1$ first | Next midpoint |
|---:|---:|---:|---:|---:|
| 2 | 3 | 6 | 3 | 6 |
| 3 | 6 | 18 | 12 | 36 |
| 8 | 36 | 288 | 252 | 2016 |

Start with the input 2 and its midpoint 3. Retaining the intermediate value on the $n$-first path through the three admissible indices gives precisely $2,3,6,18,36$ after removing repeats. At $n=2$ the factor 1 does nothing. At $n=3$ **both** paths are legal strict products even though the direct squaring $6\cdot6$ would repeat a parent.

This also recovers the distinction between the [two reciprocal budgets](../simplex_spc_cover_ledgers_20261208/README.md). Each of the three children $12,18,36$ is 6 times one of the original $2,3,6$. Replacing 6 by the three children preserves the reciprocal sum. Keeping 6 and omitting 12 gives $13/12$ instead. More generally the three children $(n-1)m_n,nm_n,n(n-1)m_n$ contribute $2/(n-1)$ times the reciprocal of $m_n$, exactly one copy only at $n=3$.
