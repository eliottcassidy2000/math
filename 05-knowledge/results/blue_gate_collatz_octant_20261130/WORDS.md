# Reading the Hamilton paths of the first blue gate

**PROVED.** Give the vertices of the first gate $Z_n$ their path labels $0,\ldots,n-1$, where $n\ge3$. An edge goes up if its labels are consecutive and goes down otherwise. For a directed Hamilton path $v=(v_0,\ldots,v_{n-1})$, record the sequence $s_i=v_i+v_{i+1}\pmod q$. For any odd $q\ge3$ this sequence distinguishes **all** such paths if and only if $q\ge n$. At those moduli only the first two readings are needed to identify the start. From there the decoder streams the remaining vertices. At the modulus $q=2n-3$ of the one-eighth table, the record also distinguishes blue paths by the simple test below.

## Where the readings come from

At the native modulus write $q=2m+1$, $n=m+2$ and $\alpha=m+1=1/2\pmod q$. The first blue move fixes the unique ascending Hamilton path of the transitive tournament and complements all its other arcs. The free pairs $i<j$, $j-i\ge2$, correspond to wedge tiles $(a,b)=(i+1,j-1)$, so the product on the tile and its blue reflection give
$$
        i+j=a+b=\alpha+2[ab-(\alpha-a)(\alpha-b)]\pmod q .
$$
For a consecutive pair the same table read uses the two consecutive indices in reverse order; zero axes have known product zero. Thus every step on a gate path is readable. For a different modulus, one may compute the sum by the ordinary table reads $xy$ and $(1/2-x)(1/2-y)$. [Wedge identification and the two different reflections](../ramanujan_collatz_eighth_wedge_20261130/README.md)

## Why two sums locate the start

Use the inherited description of the paths as ascending consecutive intervals read from highest interval to lowest, with adjacent singleton intervals forbidden. Suppose two paths have the same first two sums modulo an odd $q\ge n$. If both ascend at the same one of those steps, a common sum $2x+1$ determines the common initial label of that step because 2 is a unit and labels are distinct modulo $q$. The first sum then gives a common start. [Gate paths and the composition grammar](../metagraph_gate_journey_exponential_shell_20261130/README.md)

Otherwise, to have different starts, one path must begin with a singleton interval: if both first intervals had size at least two they would share an ascent, and two singleton starts would both equal $n-1$. The singleton path begins at $n-1$ and ascends at the second step, since its next interval has size at least two. The other path must therefore begin with an interval of exactly size two. Its first two labels are $n-2,n-1$. Equality of the first sums forces the singleton path to begin $n-1,n-2$, a forbidden move in $Z_n$. This proves the claimed two-reading decoder. Once $v_0$ is fixed, $v_{i+1}=s_i-v_i\pmod q$. Reject a putative input if the reconstructed list fails to be a directed permutation of the specified labels.

One reading cannot always suffice at $n\ge4$. Compare a path beginning with the top three labels in increasing order to one beginning with the top singleton followed by a size-three interval. Both first sums are $2n-5$; any remaining bottom interval completes them. For $q<n$ one can even make the full **vertex** residue sequences coincide. At $n=q+1$ the increasing path and $(q,1,2,\ldots,q-1,0)$ work. At $n=q+2$ use the increasing path and $(q,q+1,2,3,\ldots,q-1,0,1)$. For $n\ge q+3$, prepend the common increasing interval $q+1,\ldots,n-1$ to the two $q+1$ examples. This proves sharpness for every odd modulus.

## Blue lines as an arithmetic word test

The fixed positional reflection is $x\mapsto n-1-x$. Reversing and reflecting a path sends its sum word to $s'_i=2(n-1)-s_{n-2-i}$. The decoder is injective for $q\ge n$. At $n\ge4$ the gate is rigid, hence its positional reflection is its only anti-automorphism. Therefore a path supplies a blue incidence exactly when
$$
     s_i+s_{n-2-i}=2(n-1)\pmod q\quad\text{for every }i .
$$
At $q=2n-3$ the right side is **one**. The other words occur in distinct mirror pairs. The word also recovers the next metagraph endpoint by applying the native move to its decoded path. At $n=3$ the same test detects the path fixed by the particular reflection; the triangle's rotations identify all three incidences. [First blue incidence and the automorphism convention](../blue_gate_spectrum_20261117/README.md)

| Gate order | Native modulus | Directed Hamilton paths | Blue words | Remaining mirror pairs |
|---:|---:|---:|---:|---:|
| 5 | 7 | 9 | 3 | 3 |
| 6 | 9 | 17 | 5 | 6 |
| 7 | 11 | 31 | 5 | 13 |
| 8 | 13 | 57 | 9 | 24 |
| 9 | 15 | 105 | 9 | 48 |

## Unknown labels on the board

There is also a recovery result for arbitrary vertex readings, independently of whether they form a permutation. If a connected graph supplies $x_i+x_j$ on its edges over any odd modulus, a second compatible labelling must differ by $+u,-u$ on alternate steps. An odd circuit forces $2u=0$ and gives unique recovery. If the graph is bipartite, all $q$ choices are possible. Consequently long free tiles alone can recover an unrestricted residue at every vertex of the labelled gate exactly from order **five** onwards: $0,2,4$ form an incidence triangle, and all other vertices have a long edge connecting them to this component. At orders below five the free graph has a bipartite component. The triangle here need only be odd as an undirected circuit.

For the actual blue reflection write $\sigma i=n-1-i$ and suppose unknown labels satisfy $x_{\sigma i}=\alpha-x_i$ at the native modulus. Put $u_i=x_i-\alpha/2$ and $r=\lfloor n/2\rfloor$. There are $r$ free residues, with $u_{\sigma i}=-u_i$. Store on a long tile the measurement $(x_i+1)(x_j-1)$ for $i<j$. Its mirror tile supplies $(\alpha-(x_j-1))(\alpha-(x_i+1))$. Subtraction therefore gives $u_i+u_j$ after the fixed shift. Exactly $r$ mirror-orbit sums suffice at every $n\ge5$; fewer cannot encode $q^r$ possible assignments in $q$-valued sums.

For odd $n=2r+1$ use the center $r$ with the $r-1$ lower vertices $0,\ldots,r-2$, then use the free edge from $r-1$ to $2r$. For even $n=2r\ge6$ read the $r-1$ edges from $i=1,\ldots,r-1$ to $n-1$; these give all the differences $u_i-u_0$. The edge $(0,2)$ gives $u_0+u_2$, hence $u_0$ by division by two. This optimum concerns the sum carried by each orbit; the two separate products can retain additional nonlinear information.

Run `python3 -B WORDS.py` for the word decoder, direct permutation controls through eight vertices, the first-sum prefix checks, and the smaller-modulus collisions. The proofs apply at every size.
