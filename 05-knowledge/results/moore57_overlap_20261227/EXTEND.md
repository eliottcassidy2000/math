# One fewer word already forces the graph

**PROVED.** In the [unsigned difference criterion](FRUIT.md), one can ask for just **3,249** words of length **3,250**. Every such family over any modulus $m\ge7$ has a **unique** completing word. Hence even this smaller existence question is equivalent to degree-57 Moore existence.

Use the same binary-star argument. Its 3,248 two-sets have a common center and occupy exactly 3,249 positions. At each of these positions there is one exceptional word, and at the remaining position the bit is constant. Translate the anchored positions by their exceptional value. The last coordinate can be translated into $\{-1,1\}$, since its values are all equal or the two outer residues. Thus we obtain an integer matrix $K$ with $n=3250$ rows and $q=3249$ columns. Its top square block has zero diagonal, with every other entry of the whole matrix in $\{-1,1\}$.

The column calculation is unchanged. Set
$$
 K^\top K=225I+3024J,\quad
 \Lambda=225+3024q=9\,825\,201,\quad
 r=K\mathbf1,\quad \|r\|^2=q\Lambda .
$$
The spectrum of $KK^\top$ consists of $\Lambda$ along $r$, 225 on the remaining column space and zero in the one missing direction. Consequently
$$
 KK^\top\ \preceq\ 225I+(3024/\Lambda)rr^\top
$$
in the positive semidefinite order. At each anchored row the diagonal is 3248, giving $r_i^2\ge3023\Lambda/3024>3133^2$. At the last row the diagonal is 3249, giving $r_*^2\ge\Lambda>3134^2$.

Negate rows so their sums are negative. By parity, write $r=-3134\mathbf1-\delta$ with $\delta_i=2k_i$ on anchored rows and $\delta_*=1+2k_*$ on the last, all $k$ nonnegative integers. The exact excess in the squared norm over this lower bound is
$$
 q\Lambda-q\cdot3134^2-3135^2=714\,780=57(3136^2-3134^2).
$$
Each unit of $k$ costs at least $3136^2-3134^2$, with equality only for the first unit on an anchored row. Thus $\sum k\le57$ and $\|\delta\|_1\le115$.

Now $K^\top r=\Lambda\mathbf1$, so each column sum $s$ satisfies $|3134s+\Lambda|\le115$. Since $\Lambda=3134\cdot3135+111$, the only integer possibility is $s=-3135$. Equating the total row and column sums gives $3134q+3135+2\sum k=3135q$, so $\sum k=57$. Every increment has the minimum cost. Hence $k_i\in\{0,1\}$ and $k_*=0$.

Append the column $y=-3135\mathbf1-r$. It is $\pm1$ on the first $q$ positions and zero on the last. Also
$$
 K^\top y=(3135^2-\Lambda)\mathbf1=3024\mathbf1 .
$$
Thus each old word differs from it by one in two positions and by two in exactly 112 positions. Undo the coordinate translations, row signs and permutation to obtain the additional word in the original table. The full [recovery argument](FRUIT.md) now applies.

**Uniqueness.** Since $|r_*|=3135<3249$, the unused coordinate already takes both outer values. In a completion the binary star must extend on that coordinate, so the added value there must be the unique middle residue. At each anchored coordinate the exceptional old word stays exceptional and the added entry must be $\pm1$ in the translated coordinates. In any such completion the full square Gram calculation forces every row sum to have absolute value 3135. Their signs are already fixed by the negative partial sums, since one entry can change a row sum by at most one. This forces precisely the column $y$ above.

The proof requires the common length 3,250 and the exact unsigned difference counts. It establishes completion, leaving the construction or exclusion of such a family open.
