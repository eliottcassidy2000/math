# A spatial phase shift can change the winner after all 39 chess readings

**PROVED.** Take Rule 30 with fast tilt $G=\sigma^{-7}F$. Mark an origin on each tape and take a tilted history of period dividing eight. The eight consecutive time rows of its eight-site strip are unrestricted eight-bit words. Play ordinary normal Nim with these eight words as heap sizes, with the first strip column the high bit. Choose the marked history uniformly. Conditional on **any** set of four-family chess-line parities for which the original game is losing, shifting the spatial origin by one site leaves a losing game with probability **$65/128$** and gives a winning game with probability **$63/128$**. This holds separately on each compatible rank-39 scan result. Advancing tilted time, on the other hand, cyclically permutes the heaps and preserves their exact nimber. [Fast-tilt strip conjugacy and spatial update](../weil_rule30_fast_tilt_full_shift_and_wave_parity_20261211.md) · [Four-line ghost polynomial](CHESS-CLOCK-GHOSTS.md)

Write $C_i$ for the eight physical bits in file $i$, $a_i$ for their parity, and number the files from zero. Nim's XOR before the shift is the word $(a_0,\ldots,a_7)$. Spatial translation drops file zero and appends the one-step Rule 30 output of files $0,1,2$ from the preceding time row. The time-row permutation leaves file parity unchanged. Thus its new nimber, in ordinary binary coordinates, is
$$
 \big(a_1,\ldots,a_7,\;a_0+a_1+a_2+C_1\cdot C_2\big).
$$
The dot product is over $\mathbb F_2$. Every quantity here is an observable of the physical tilted history. The only unknown bit left after the scans measures the number of times the two adjacent sites were both live, modulo two.

**Why 39 readings leave this bit.** More generally take a rectangular strip with $r\ge7$ time rows and $L\ge6$ spatial sites, tilt $\sigma^{-(L-1)}F$ and time period dividing $r$. The kernel of the four ordinary line-parity families projects on files 1 and 2 onto the full product $E_r\times E_r$, where $E_r$ is the space of even-parity $r$-vectors. To prove this, write a ghost as
$$
 (1+x)(1+y)(x+y)(1+xy)Q(x,y).
$$
The four file coefficients of the prefactor are $(a,b,b,a)$ with $a=y(1+y)$ and $b=(1+y)(1+y+y^2)$. If $Q_i(y)$ is its quotient's file $i$, the two projected files are $aQ_1+bQ_0$ and $aQ_2+bQ_1+bQ_0$. The $Q_0,Q_1,Q_2$ are unrestricted polynomials of degree at most $r-4$. Put $s=1+y+y^2$. Setting both outputs to zero gives exactly
$$
 Q_0=y^2T,\qquad Q_1=ysT,\qquad Q_2=s(1+y^2)T.
$$
Indeed after canceling $1+y$ in the first equation, $yQ_1=sQ_0$ forces $Q_0=yR$ and $Q_1=sR$. The second equation then forces $y\mid R$. The last degree bound becomes $\deg T\le r-8$, leaving $r-7$ kernel dimensions. The projection thus has rank $3(r-3)-(r-7)=2(r-1)$, the full dimension of $E_r\times E_r$. At $r=6$ the three quotient files supply just nine dimensions for ten requested parities. At $L=5$ two available quotient files supply at most $2(r-3)$. Both size thresholds are sharp for this projection.

Conditional on any compatible line scan, $(C_1,C_2)$ is therefore uniform on two independent parity cosets. At $r=8$, character orthogonality gives
$$
 \mathbb E[(-1)^{C_1\cdot C_2}\mid\text{scans}]
  =\begin{cases}1/64,&a_1=a_2=0,\\0,&\text{otherwise}.\end{cases}
$$
Indeed averaging in $C_2$ kills every $C_1$ except zero and the all-ones vector. Both have even parity, and their contributions are $1$ and $(-1)^{a_2}$ out of $128$ choices. Thus the unknown bit is exactly fair if either file has odd parity. On a losing input all file parities are zero, so it alone decides the winner and gives the claimed probabilities. On a general admissible rectangular strip, the conditional chance of remaining losing from a losing scan is $1/2+2^{1-r}$ for even $r$ and $1/2+2^{-r}$ for odd $r$, since the all-ones vector belongs to the even coset precisely when $r$ is even.

## Marking a history of least period eight

**PROVED.** If the tilted period must be *exactly* eight, a losing scan has one of two survival probabilities after spatial translation. It is $2377/4681$ when the scan can also be produced by a four-row pattern repeated twice. It is $65/128$ on all the other losing scans. Precisely $2^{22}$ of the $2^{31}$ losing scan outcomes have the first value.

Every proper subperiod of eight divides four, and every repeated four-row pattern has each physical file repeated twice. Both its original Nim sum and its shifted Nim sum are therefore zero. A compatible scan contains exactly $2^{10}$ such boards. Indeed a repeated board is the polynomial $(1+y^4)B(x,y)$ with $\deg_x B\le7$, $\deg_y B\le3$. Since $1+y^4=(1+y)^4$, the four-line ghost divisibility condition reduces to
$$
           (1+x)(x+y)(1+xy)\mid B(x,y).
$$
The factors are distinct irreducibles and only the removed factor $1+y$ divides $1+y^4$. The quotient has degrees at most four and one in $x,y$, respectively. Its ten free binary coefficients give the claimed kernel size and rank $32-10=22$ on the repeated boards. On all boards the scan has rank 39, contains all eight independent file parities, and has fibers of size $2^{25}$. Removing $2^{10}$ guaranteed losses from a compatible losing scan gives
$$
 \frac{(65/128)2^{25}-2^{10}}{2^{25}-2^{10}}=\frac{2377}{4681}.
$$
Exactly $2^{-9}$ of the losing scan outcomes see this correction when scan outcomes themselves are counted equally.

The argument extends to $r=2^b\ge8$ time rows and $L\ge6$ files. Write $m=r/2$ and $p_r=1/2+2^{1-r}$. The entire set of proper periods is the space of repeated $m$-row blocks. In a compatible losing scan the count of these is $H=2^{(L-3)(m-2)}$ by the same three-factor quotient, and the full fiber has $J=2^{(L-3)(r-3)}$ boards. Thus exact-period survival is $(Jp_r-H)/(J-H)$ on these scans and $p_r$ on all other losing scans.
