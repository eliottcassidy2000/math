# Different prime aliquot towers meet at most three times

The [20-step dyadic–ternary compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md) and its [lateral extension](https://github.com/eliottcassidy2000/math/blob/7e9e85f46b8f4c0056aa4efadc6f99c023496654/research/collatz-lateral-first-hit-joins-dyadic-ternary-compiler.md) keep an exact inverse guard and a separate integer height comparison. The [20–41 aliquot archive](https://github.com/eliottcassidy2000/math/blob/0f02c5e1f140c54e92a7f49caf6773323c4f26f4/05-knowledge/results/collatz_39_40_41_aliquot_hinge_20261208/README.md) and [one-prime two-meeting result](https://github.com/eliottcassidy2000/abstract-structures/blob/882aef47481bb01c90f2dc45a6411b8c7f7d96ab/concepts/guarded-computation/collatz-nine-eight-spill-stable-reverse-tree-and-aliquot.md) motivate the natural mixed-prime question.

Let p,q be different primes, u,v fixed positive cores with p∤u, q∤v. For nonnegative exponents a,b, compare the actual one-step aliquot images of p^a u and q^b v. There are **at most three meetings** (indeed at most three exponent pairs even allowing equal starts). The bound is sharp for p=2, q=5, u=3, v=1:
~~~
sources  3 and   5 both map to   1
         6 and  25 both map to   6
        96 and 625 both map to 156.
~~~
In every row the two starts are distinct. The middle target is fixed by aliquot iteration, so this example also gives a literal common-future certificate, not an analogy with modular coverage.

## Exact transfer and double-prime guard

Write σ for the sum of all positive divisors and s(x)=σ(x)−x. For a prime not dividing u, multiplicativity gives
~~~
(p−1)s(p^a u) = [pσ(u)−(p−1)u]p^a−σ(u).
~~~
Thus an incoming receipt for specified target z is a power test, not just a residue: `((p−1)z+σ(u))/(pσ(u)−(p−1)u)` must be a nonnegative integral power of p. A cross-driver meeting exactly solves
~~~
A p^a − B q^b = C,
A = (q−1)[pσ(u)−(p−1)u],
B = (p−1)[qσ(v)−(q−1)v],
C = (q−1)σ(u)−(p−1)σ(v).
~~~
Here A,B are positive integers. If C=0, there is at most one solution, because dividing two solutions would equate nontrivial powers of distinct primes. If C≠0, exchange the two towers when needed to make C positive, then use [Scott–Styer, Theorem 3](https://arxiv.org/pdf/1102.4834#page=8). This theorem bounds the number of nonnegative exponent pairs in a **single signed difference** by three without restricting gcd(Ap,Bq). The load-bearing proof subtracts the two least solutions, puts later exponent differences into common power rails by multiplicative orders, and uses the uniqueness part of the He–Togbé repunit-equation result to rule out a fourth. It is not a bound on a variant mixing sums and differences, nor on a changing core.

For the example, equality reduces to 2^(a+2)−5^(b−1)=3 (no solutions with b=0). The pairs (a,b)=(0,1),(1,2),(5,4) can be checked by integer arithmetic, and the theorem excludes others. For two distinct meetings with Δa,Δb>0, direct subtraction also gives exact clock conditions
~~~
v_p(q^Δb−1) = v_p(A)−v_p(B)+a_first,
v_q(p^Δa−1) = v_q(B)−v_q(A)+b_first.
~~~
These are the closest analogues here of the two guard registers in the Collatz compiler. They restrict candidate distances using multiplicative orders; the exact integer difference and the height comparison still have to be checked. When the same prime drives both towers, the smaller unequal exponent can instead be fixed directly by the valuation of the intercept difference, allowing the sharper two-meeting cap. Neither theorem makes general aliquot behavior periodic.

See also the [independent concurrent calculation](https://github.com/eliottcassidy2000/math/blob/3e943a3edb118f8b3f145c125ef9cf53af7c5256/research/aliquot-distinct-prime-fixed-core-towers-sharp-three-meetings.md), which arrives at the same example and bound.
