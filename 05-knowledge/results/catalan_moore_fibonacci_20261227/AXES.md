# One coefficient array and a moving Fibonacci coordinate

**PROVED in this note.** We read “odd functions” in the sense of [LEM-004(a), tournaments are odd functions](../../../01-canon/theorems/LEM-004-tournaments-are-odd-functions.md). The precise axes below are scale and number of selected opposite pairs. The former is also the diameter parameter of the degree-two Moore line. Degree itself will be an evaluation parameter. This distinction matters because changing polygon sides and changing simplex dimension have different growth laws.

## Recover both figurate families

For $D\ge1$ an odd sign function on the nonzero residues modulo $2D+1$ chooses one sign for each opposite pair. Fix representatives $1,\ldots,D$ and give weight $x$ to a positive choice on a representative and 1 to a negative one. With the empty choice at $D=0$ the inventory is
$$
 O_D(x)=(1+x)^D,\qquad a(D,k)=[x^k]O_D(x)=\binom Dk.
$$
For all real-valued odd functions the dimension is $D$, while the number of sign choices is $2^D$. Coordinates of the inventory depend on the chosen representatives. Changing them preserves the total and the inventory over all choices, but can change an individual function's weight.

The [polygonal and simplex axes](../moore_chanpak_pollock_sign_axes_20261203/README.md) are recovered by
$$
 S_k(n)=a(n+k-1,k),\qquad P_s(n)=a(n,1)+(s-2)a(n,2)
$$
for $n,k\ge1$ and $s\ge3$. Thus $S_2=P_3$ by Pascal addition. Varying $s$ changes the multiplier on a single column. Varying $k$ moves between columns and shifts the row needed for a fixed $n$. For example $P_s$ is quadratic for every $s$, whereas $S_3$ is cubic. This is a common array with two different ways of reading it.

## The same array in the Moore bound

Put $B_0(d)=1$ and $B_D(d)=1+d\sum_{j=0}^{D-1}(d-1)^j$. This counts the vertices available in a breadth-first expansion without collisions. It is an upper bound, even when no graph attains it. At $d=2$ it is $2D+1$, attained by the odd cycle. At $D=2$ it is $1+d^2=1+P_4(d)$. There is a stronger identity for **all** coefficients at degree two.
$$
 \boxed{[x^k]B_D(2+x)=a(D,k)+2a(D,k+1).}
$$
Indeed $xB_D(2+x)=(2+x)(1+x)^D-2$. The constant column is $2D+1$, the linear column is $D^2$, and the transformation from the row of $a$'s to this row is upper triangular with diagonal 1. One can recover all of $a$ by back substitution. In particular the square on the diameter-two axis is also the first variation in degree on the degree-two axis.

Let $H_0=1$ and $H_D=B_D-B_{D-1}$ for $D\ge1$. The actual shell identity is
$$
 H_D(2+x)=(2+x)(1+x)^{D-1}=O_D(x)+O_{D-1}(x).
$$
For $D\ge1$ a shell can therefore be enumerated as odd sign choices at two consecutive sizes. There is no canonical map from these signs to a vertex of an unspecified graph.

## Move along the diagonal

Following the [earlier Fibonacci diagonal](../../../07-reflections/farey-fibonacci-additive-basis-carrier-s169.md), keep $D+k=N$ instead of a fixed $D$. Give a separate weight $u$ to column $k$ by defining
$$
 G_N(u)=\sum_{k=0}^{N}u^k [x^k]H_{N-k}(2+x).
$$
For the generating function, substitute $x=uz$ into $\sum_{D\ge0}H_D(2+x)z^D$. Hence
$$
 \sum_{N\ge0}G_N(u)z^N=\frac{1+z}{1-z-uz^2},\qquad
 G_0=1,\quad G_1=2,\quad G_{N+2}=G_{N+1}+uG_N.
$$
At $u=1$ the sequence is $F_{N+2}$, with $F_0=0,F_1=1$. For the **ball** the diagonal is the sum of all prior shell diagonals, $F_{N+4}-2$ at $u=1$. In particular the shell at $N=4$ is $8$, the ball is $19$. Switching these two objects loses the intended coordinate.

This recurrence also acts on an actual diameter-two Moore graph. On the subspace orthogonal to constants set $X=I+A_G$. Then $X^2=X+(d-1)I$ by [the Moore identity](QUARTET.md#the-moore-test-is-exactly-the-same-divisor-test). Consequently the coefficient of $X$ in the quadratic reduction of $X^{N+1}+X^N$ is exactly $G_N(d-1)$, by the same recursion and initial values. This extends the [centered Fibonacci operator](../moore55_level11_signed_fibonacci_diagonals_20261201/README.md). Here $u=d-1$ indexes the recurrence, whereas $x=d-2$ was used in the original Taylor expansion. The diagonal operation changes the coordinate.

## The two sums meet at a single index

Set $n\ge2$, $t=2n-1$, $u=n(n-1)$ and $d=u+1$. Then $4d-3=t^2$, and the two roots of the recurrence are $n,1-n$. Explicitly
$$
 G_N(n(n-1))=\frac{(n+1)n^N+(n-2)(1-n)^N}{2n-1}.
$$
This follows from the roots and the two initial terms. Now compare the two pairs
$$
 I=(n,t),\qquad E=(n-1,d).
$$
They have sums $3n-1$ and $n^2$ respectively, the latter the square polygonal number. The difference $n^2-3n+1$ equals $+1$ exactly for $n=3$. Equivalently,
$$
 G_2(n(n-1))-(n+t)=(n-1)(n-3),\qquad
 n^2-G_2(n(n-1))=n-2 .
$$
At the unique meeting $n=3$ the degree is 7, the gap is 5 and the two nonprincipal adjacency eigenvalues are $2,-3$. The arithmetic becomes
$$
 \boxed{G_2(1)+G_3(1)=3+5=G_4(1)=G_3(2)=G_2(6)=8},
 \qquad
 \boxed{(3-1)+7=2+7=3^2=9}.
$$
Indeed $G_N(2)=2^N$ and $G_N(6)=(4\cdot3^N+(-2)^N)/5$. Thus the same 8 has three coordinates $(N,u)=(4,1),(3,2),(2,6)$. Following the next diagonal point $(1,18)$ gives **2**, so the five supplied labels do not continue a constant-value path.

## Where 18 and 36 enter

The [archived midpoint calculation](../moore_3_5_15_interpolation_hinge_spc_20261208.md#4-why-the-hinge-is-exactly-6to18to36) uses
$$
 m(t)=\tfrac12(t+d)=\frac{(t+1)(t+3)}8=T_n.
$$
At the three [logarithmic exceptions](QUARTET.md) this gives

| $t$ | $n$ | $d$ | $m(t)$ | $d-2$ |
|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 3 | 1 |
| 5 | 3 | 7 | 6 | 5 |
| 15 | 8 | 57 | 36 | 55 |

The label 2 is the pentagon degree and also the smaller base of the consecutive powers. The number 18 is the midpoint of the dilated pair $3(5,7)=(15,21)$. Recomputing the degree at the new gap gives $(15,57)$, with midpoint 36. Indeed $m(3t)-6m(t)=3(t-5)(t+1)/8$. Only $t=5$ among positive gaps makes the recomputed midpoint twice the dilated one. The same pair $18,36$ selects two different [simplex columns](../prime_cycle_surfaces_20261207/DIMENSIONS.md), where $S_{18}(2)+S_{36}(2)=19+37=56=d(15)-1$. No existence statement for a graph at 57 is used.
