# The last two forbidden cyclic words are related by reversal

**FINITE-EXACT.** Use the [signed-child recurrence](../moore57_projection_20261227/DOUBLING.md) with the same matrix, displacement and starting convention, and impose the [Zeckendorf digit rule](../littlewood_zeckendorf_gilbreath_pascal_two_tiling_nonautomatic_20261212.md) on its choices. Each upper choice must be separated from the next by at least one lower choice. The rule concerns the digit language. We still read a word by the signed-child recurrence, not by summing Fibonacci place values.

Let $M=63\cdot71=4473$, $G=(\mathbb Z/M)^2$, and set
$$
 T=\frac1{20}\begin{pmatrix}25&-225\\-1&25\end{pmatrix},\quad
 v_i=-2T^i e_1,\quad D(w)=\sum_{i=0}^{m-1}d_i v_i.
$$
Here the rightmost digit has index zero and leading zeros matter. Let a path word have no consecutive ones. A cycle word must also avoid simultaneous ones at its two ends. The two readings are $a-15b$ and $a+15b$ at displacement $(a,b)$. Their common kernel has size three. There are 20,007,729 states and 6,669,243 compatible pairs of readings.

| Digit rule | First full coverage of compatible readings | First full coverage of the plane |
|---|---:|---:|
| Unrestricted, inherited | 29 | 30 |
| Path | 40 | 42 |
| Cycle | 40 | 43 |

At 39 digits the path and cycle miss respectively two and twenty pairs of readings. At 41 digits they miss 38 and 146 full states. At 42, the **only** two missing cycle states are
$$
                 (1143,3291),\qquad(3213,4146).
$$
They are exchanged by reversing the 42 positions. Each has exactly three path representatives and every one begins and ends in 1. For example the first has the representative `100001000101000100100010100000101010010101`. Prefixing a zero repairs the endpoint contact. At 43 there are respectively nine and ten cycle representatives. The 41, 42, 43 boundary concerns widths, while the two tournament heights 41 and 43 concern path counts. No identification of these types is needed.

**Exhaustion.** In [the board calculation](independent.cpp) keep two sets of displacements conditioned on the first digit $d_0$. Appending a zero preserves the previous set. Appending a one translates the set two widths back by $v_{m-1}$ since the intervening digit is forced to zero. At width one only the zero start has an empty predecessor. For cycles use the whole zero-start set and only the preceding one-start set, forcing the final zero there. Sets are stored as rows of bits with cyclic shifts. Project by unioning triples of rows separated by 1491. Padding a zero shows monotonicity for all three languages. [Exact counts](independent.out). The [separate enumeration](check_boundary.py) joins two halves, matching displacement differences and testing both seams on the actual bit masks.

## The 48 missing states before imposing adjacency

For unrestricted words reversal and complementation act on displacements by
$$
 U_m(a,b)=T^{m-1}(a,-b),\qquad V_m(w)=\sum_{i<m}v_i-w.
$$
Indeed the reflection conjugates $T$ to its inverse and fixes $e_1$. The two involutions commute and preserve missing states. On the [48 holes at 29 steps](../moore57_projection_20261227/plane.out) their fixed counts are zero and zero, and the product fixes 16. There are **eight orbits of size two and eight of size four**. Forty projected pairs lose one lift and four lose two. The holes concern a missing coordinate over 63. All reading pairs already occur, so labeling the holes by the two readings alone loses four distinctions.

There are also 48 six-vertex tournament classes with $H\ge9$, leaving eight smaller ones. But ten of the 48 are self-converse. Consequently no bijection of these sets carries converse to reversal, complement, their product or the identity. For an arbitrary marking by the 48 states plus eight additional labels, one may still ask matchings to move a state anywhere in its orbit and to permute the eight extra labels freely. The [matching bound](SIX.md) forces 73,000 violations even with that freedom. This uses the orbit sizes, without identifying any tournament with a preferred word.

## Where Gilbreath XOR acts exactly

**PROVED.** Work in the group algebra $\mathbb F_2[G]$ with basis $X^u$, $X^uX^v=X^{u+v}$. The parity of the number of unrestricted words at each displacement is the coefficient in
$$
                 A_m=\prod_{i<m}(1+X^{v_i}).
$$
Under the first reading $v_i$ maps to $-2\cdot2^i$. The image is $(1+X^{-2})^{2^m-1}$. Thus it is exactly an ordinary Pascal stencil wrapped around the modulus. Absolute differences reduce to XOR modulo two, producing that same stencil after $2^m-1$ differences. This equality retains parity and loses magnitude. Even parity could mean zero or many words.

On the full plane the shift of one position does not double the displacement. In fact the **first scalar shift** is 315 positions. For $T^k$ the lower left entry is $-(4^k-1)/(30\cdot2^k)$, with the factor of three canceled over the rationals before reduction. The upper right is 225 times this and the diagonal entries agree. Thus the criterion is $3M\mid4^k-1$. Direct iteration gives
$$
              T^{315}=3977 I,\qquad 3977=(8\bmod63,1\bmod71),
              \qquad T^{630}=I .
$$
The scalar at 315 equals $2^{315}$ modulo $M$. In particular $A_{630}=A_{315}^{1+2^{315}}$. The shorter period of 35 on the 71 component alone cannot substitute for this scalar shift.

For the Zeckendorf constraint the missing datum is the end of the preceding word. Put
$$
 C_m=\operatorname{tr}\prod_{i=0}^{m-1}
 \begin{pmatrix}1&X^{v_i}\\1&0\end{pmatrix}.
$$
The two states are the previous digit. Taking the trace closes the seam, so $C_m$ counts cycle words modulo two. If $T^m=I$, the matrix product repeats and $C_{2m}=C_m^2$ by characteristic two. Equivalently an even number of nonrepeated words at any displacement cancels in pairs under half-rotation. Since $M$ is odd, every displacement $u$ at width $m$ has exactly the parity of $2u$ at width $2m$. This applies at all multiples of 630, or multiples of 35 on the 71 component.

There is also an exact rule at the halfway point. Write $c_m(u)=[X^u]C_m$. For every $u$ fixed by multiplication by 3977,
$$
                  c_{630}(u)=\sum_{3978v=u}c_{315}(v)\pmod2 .
$$
Indeed rotating a 630-word by 315 slots multiplies its displacement by 3977, so on that fiber only repeated words contribute. A repetition gives $v+3977v$. There are $9^2$ possible preimages because $\gcd(3978,4473)=9$ and the fixed coordinates are exactly the multiples of nine. This is a concrete obstruction to treating the two projected coordinates as interchangeable under a digit shift. The results give neither a parity criterion for reachability nor a construction of a Moore projection.

## Reproduce

```sh
d=$(mktemp -d)
c++ -std=c++17 -O3 independent.cpp -o "$d/independent"
"$d/independent" | diff -u independent.out -
python3 -B check_boundary.py | diff -u check_boundary.out -
```
