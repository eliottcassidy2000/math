# A single internal arc subtracts a rooted endpoint count

**PROVED.** For every nonempty tournament $B$ with marked vertex $b$, there are two explicit tournaments on its vertices and five additional vertices, differing only at one arc. Changing that arc subtracts exactly $2s_b(B)$ Hamiltonian paths, where $s_b(B)$ counts the Hamiltonian paths starting at $b$. If $B$ is strong, both outputs are strong. The marked root survives the operation, and iterating at this same root gives a family of $2^k$ distinct strong heights with independently additive switch losses from any strong seed.

## The five added vertices

For a tournament $A$ let $h_A$ be its Hamiltonian path count and take $h_\varnothing=1$. Write $s_a,e_a$ for its counts starting and ending at $a$. Let $R_a$ count two ordered paths partitioning $A$, the first optional and the second starting at $a$. Its reversed version $R'_a$ has one distinguished path ending at $a$ and one optional path. The [one-arc join law](../single_cycle_floor_crevasses_lorentzian_joins_20261104.md) starts from $A\to B$ and reverses only $a\to b$ to $b\to a$. Its height is
$$
       h_J=h_A h_B+R_a(A)R'_b(B)-e_a(A)s_b(B).
$$
Paths with no backward traversal give the first and third terms. A path traversing $b\to a$ has independently a possibly empty first $A$-piece and a final $A$-piece starting at $a$, and independently a first $B$-piece ending at $b$ and a possibly empty final $B$-piece.

Let $A_0$ have the increasing order $0<1<2<3<4$ with $0\to4$ reversed. Form $A_1$ by additionally reversing $0\to2$, and mark $a=4$ in both. Each kernel is strong. Their complete required statistics follow by counting paths in subsets of these five vertices. Here $Q$ counts two ordered, optional paths covering the whole tournament.

| Kernel | $h$ | $R_4$ | $e_4$ | $Q$ | $R'_4$ | $s_4$ |
|---|---:|---:|---:|---:|---:|---:|
| $A_0$ | 9 | 9 | 1 | 84 | 15 | 1 |
| $A_1$ | 9 | 9 | 3 | 84 | 21 | 1 |

In particular the two positive terms of the join law stay fixed. The increase in $e_4$ costs exactly two copies of $s_b(B)$. At the internal arc $0\to2$ this is a *decrease* from $9h_B+9R'_b(B)-s_b(B)$ to $9h_B+9R'_b(B)-3s_b(B)$. The difference vanishes exactly when no Hamiltonian path starts at $b$. Since the kernels and $B$ are strongly connected in the strong case and the joined pieces have arcs in both directions, the outputs are strongly connected. The [concurrent five-site switch](../chanpak_endpoint_product_tournament_switch_20261202/README.md) uses these same two kernels under $i\mapsto4-i$. The known join law above supplies the negative term; keeping the other two terms fixed across one literal internal switch is the additional ingredient.

**FINITE-EXACT minimality.** On all 806 rooted labeled undirected edges of the tournament edit cubes of orders one through four, equality of $h$ and $R_a$ across the edit forces equality of $e_a$. Thus five is minimum for a kernel with these two individually fixed positive registers and a changing endpoint count. The statement concerns that specified kernel design.

## Two independent input factors in one strong output

Let $U,V$ be any nonempty tournaments and $u\in U$. Start with $U\to V$, add a new $b$ beating only $u$, and orient every other contact into $b$. Every path starting at $b$ must take $b\to u$, finish $U$, and then finish $V$. Therefore
$$
       s_b(B)=s_u(U)h_V .
$$
With $s_u(U)>0$ this $B$ is strong: $b$ reaches every vertex by the displayed path, and every vertex reaches $b$ directly or through $V$. The five-site switch thus subtracts $2s_u(U)h_V$ inside one strong tournament with both inputs variable. Replacing $U$ by its converse reads $e_u(U)$ instead. There is one unrestricted pinned factor and one unrestricted ordinary tournament height. This specialization gives no construction for two arbitrarily prescribed pinned factors.

Two individually reversible arcs do give a signed identity for *two* arbitrary pinned inputs. For rooted $(V,v)$, use $W_y=J(A_y,4;V,v)$ in place of the unmarked right factor $V$. Let $x$ govern the outer five-site switch and $y$ the inner one, giving four heights $h_{xy}$. Then
$$
  h_{1y}-h_{0y}=-2s_u(U)h_{W_y},\qquad
  h_{11}-h_{10}-h_{01}+h_{00}=4s_u(U)s_v(V).
$$
The two bits reverse two distinct literal arcs on the same vertex set. All four tournaments are strong if $s_u(U)>0$, since the wrapper is strong regardless of the internal structure of its right factor. The unrestricted product is read by a mixed difference of the four heights.

## What is retained under iteration

Retain $b$ in each joined tournament. For current input record $h=h_B$, $r=R'_b(B)$, $s=s_b(B)$, and $d=h_{B-b}$. After prepending kernel $A_\epsilon$, the new values are exactly
$$
   (h,r,s,d)\longmapsto
   \big(9h+9r-(1+2\epsilon)s,\quad
        84r-(15+6\epsilon)d,\quad d,\quad 9d\big).
$$
Indeed a path starting at $b$ must immediately take $b\to a$, since this is its sole chance to enter $A$. It traverses $A$ starting at $a$ and then the remainder of $B$. Deleting $b$ instead leaves the ordered join $A\to(B-b)$. Finally in the marked two-slot cover ending at $b$, no path can use $b\to a$, since $b$ terminates its slot. In the all-forward join the slots can be filled in $Q(A)r$ ways. A forbidden traversal $a\to b$ occurs precisely when the distinguished $B$-piece is the singleton $b$ and the preceding $A$-piece ends at $a$. This removes $R'_a(A)d$ covers. These arguments include a singleton seed.

Index $k$ kernels from the seed outwards. Set $s_0=s_b(B)$ and $d_0=h_{B-b}$. Then $d_j=9^j d_0$ and $s_j=d_{j-1}$ for $j\ge1$, independent of the chosen arcs. Reversing the $j$th internal arc from state zero to one initially subtracts $2s_{j-1}$ in $h$ and $6d_{j-1}$ in $r$. Every subsequent layer transports these two differences by the matrix with rows $(9,9)$ and $(0,84)$. At the final height the resulting loss is
$$
   L_j=2\,9^t s_{j-1}
       +54d_{j-1}\frac{84^t-9^t}{75},
       \qquad t=k-j.
$$
It is independent of all other switches, so the height at bit pattern $\epsilon$ is its value at all zeros minus $\sum_j\epsilon_j L_j$. For $j<k$,
$$
 L_j-\frac{84}{9}L_{j+1}
      =2\,9^t s_{j-1}+\frac{106}{3}\,9^{t-1}d_{j-1}>0 .
$$
The last loss is positive for a strong seed and is positive for every seed at depth $k\ge2$. Each loss then exceeds the sum of all later ones. Thus the output height determines all $k$ bits and supplies $2^k$ distinct counts on the same $5k+|B|$ vertices. This sparse set of heights leaves the general Chan–Pak attainability problem open.

Run `python3 -B one_arc_check.py` here. The [exact replay](one_arc_check.py) uses Hamiltonian endpoint dynamic programming on every subset. It checks every right input through order four, all pairs of factor-wrapper inputs through order three, and a literal four-height mixed difference with two singleton inputs. It also compares all four two-layer constructions on a directed-triangle seed with literal counts and checks every bit pattern through depth 12 against the loss formula.
