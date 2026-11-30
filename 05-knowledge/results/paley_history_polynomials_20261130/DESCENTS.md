# The polynomial of the undecided arc decodes its two histories

**PROVED.** For any finite tournament let $F_T(z)$ sum $z^b$ over all linear orderings of its vertices, with $b$ the number of consecutive steps oriented backward. Its value at zero counts ordinary directed Hamiltonian paths. Specify two marked one-vertex extensions over the same labelled base $B$, with outgoing contact indicators $x,y$. Write $\mathcal D_{x,y}(z)=F_{a\to b}(z)-F_{b\to a}(z)$ for the difference between the two completions. If $B$ is arc-transitive on $n\ge3$ vertices, this entire polynomial carries exactly two integers,
$$
 d=|y|-|x|,\qquad j=x^TSy ,
$$
where $S$ is its skew sign matrix, positive on arcs. All such bases have the following exact decoder, even when the scalar path counts have collisions.

Let $\lambda_B(z)$ be the polynomial $\mathcal D_{0,e_i}(z)/(1-z)^2$, independent of $i$, and let $\delta_B(z)=F_{B^{ij}}(z)-F_B(z)$ for any old arc $i\to j$. Then
$$
 \mathcal D_{x,y}(z)=(1-z)^2\{\lambda_B(z)d+\delta_B(z)j\},\qquad
 \lambda_B(1)=2n!,\qquad
 \lim_{z\to1}\frac{\delta_B(z)}{(1-z)^2}=-2(n-2)! .
$$
Consequently the coefficient of $(z-1)^2$ gives $2n!d$. After subtracting the known polynomial $(1-z)^2\lambda_B d$, the coefficient of $(z-1)^4$ gives $-2(n-2)!j$. The order of the zero at one is exactly two for $d\ne0$, exactly four for $d=0$, $j\ne0$, and the two completion polynomials coincide identically for $d=j=0$. This gives necessity as well as sufficiency.

## Weighted path splitting

The general-base proof upgrades the [ordinary missing-arc identity](SEAM.md). Give every backward step weight $z$ and every forward step weight one. Write $s(z),e(z)$ for the vectors of all weighted spanning lists with prescribed start or end in $B$. Let $M_{ij}(z)$ count weighted ordered pairs of nonempty lists covering $B$, first ending at $i$, second starting at $j$, with no weight charged for the gap between the lists. All weights multiply. Write $u=1-z$. Then for every $B$ on $n\ge1$ vertices,
$$
 \mathcal D_{x,y}(z)
 =u^2\{L(z)\cdot(y-x)+u\,x^TK(z)y\},\quad
 L=s+e+M^T\mathbf1+zM\mathbf1,\quad K=M^T-M .
$$
Only lists using the undecided arc survive subtraction, with factor $u$ and a sign recording the order of the two new vertices. In the order $ab$, the internal contribution after removing that factor is $(\mathbf1-ux)^TM(z\mathbf1+uy)$. The start and end contributions are $s\cdot(z\mathbf1+uy)$ and $e\cdot(\mathbf1-ux)$. Subtract their counterparts in the order $ba$ to obtain the second factor $u$ and the displayed coefficients.

At $z=1$ every list has weight one. Thus $s_i=e_i=(n-1)!$. For $n\ge2$ each $M_{ij}$ at $i\ne j$ equals $(n-1)!$ since each of the $n-1$ possible split lengths permits $(n-2)!$ orderings of the other vertices. For $n=1$ the matrix is zero. Hence $L_i(1)=2n!$ universally. For any old arc $i\to j$, direct subtraction of the lists using that arc gives
$$
 uK_{ij}(z)=F_{B^{ij}}(z)-F_B(z).
$$

Now let $B$ be arc-transitive. Vertex transitivity makes every entry of $L$ equal to $\lambda_B$. Arc transitivity makes $uK=\delta_B S$. To compute the second-order coefficient of $\delta_B$, regard $i,j$ themselves as the two new vertices over the remaining $n-2$. Each has the same outdegree in $B$, but $i$ spends one win on $j$. Hence $j$ has exactly one more win into the common base. The general formula gives $2(n-2)!$ for the coefficient of $F_B-F_{B^{ij}}$. The minus sign gives the announced decoder.

**A positive lift of ordinary physical flips.** For any vertex-transitive $B$ with an arc $i\to j$, add two vertices with their sole outgoing contacts at $i,j$, respectively. Vertex transitivity alone cancels the $L$ term, giving
$$
 \mathcal D_{e_i,e_j}(z)=(1-z)^2\big(F_{B^{ij}}(z)-F_B(z)\big).
$$
The missing arc upstairs has exactly the same signed ordinary gain at $z=0$ as the old reversal. Both size levels are actual tournaments. The additional double zero at $z=1$ records how two added vertices change the other orderings. The directed triangle gives the smallest example. The common absolute position is a separate quantity. The two contact rows and the matching of their labelled base are the data consumed by this construction.

Run the [ordering check](descent-check.py) with Python 3 for coefficient comparisons by literal enumeration. The [half-deck reconstruction](CODE.md) independently gives the descent polynomial of a doubly regular base from its smaller induced characteristic polynomials.

## A physical $11,13$ flip produces primitive integer abc triples

Take the triangle $0\to1\to2\to0$ and choose the singleton contacts $x=\{0\}$, $y=\{1\}$. The two literal five-vertex completions have polynomials
$$
 A(z)=11+34z+30z^2+34z^3+11z^4,\qquad
 B(z)=13+26z+42z^2+26z^3+13z^4 .
$$
The lift proves $B(z)-A(z)=2(1-z)^4$. In particular the ordinary flip is between 11 and 13. At $z=2$ these same labelled tournaments give the weighted counts 647 and 649. The branches share the point $z=1$ at which every vertex ordering has weight one. More explicitly set $v=z+z^{-1}-2$, the coordinate identifying $z$ with $1/z$. Then
$$
 A(z)/z^2=11v^2+78v+120,\qquad B(z)/z^2=13v^2+78v+120.
$$
The common lower coefficients are read from the merged histories. The quadratic difference at $v=0$ becomes a fourth-order difference at $z=1$ because $v=(z-1)^2/z$.

**PROVED.** Fix any prime $q\ge7$ and take $z_k=1+q^k$, $k\ge1$. For every $k$ the three positive integers
$$
 A(z_k)+2q^{4k}=B(z_k)
$$
are pairwise coprime. Indeed $A(z_k)$ is odd since $z_k$ is even, and $A(z_k)\equiv A(1)=120\bmod q$. For **any finite set of primes** $S$ there is an integer $M\ge1$ such that for every sufficiently large multiple $k$ of $M$, each of $A(z_k),B(z_k)$ has a prime factor outside $S$. The two new factors are different. To prove this, for each $s\in S$ other than $q$ choose an exponent $j$ larger than both $v_s(647)$ and $v_s(649)$, and make $M$ a multiple of the order of $q$ modulo $s^j$. Then $z_k\equiv2\bmod s^j$ and both valuations are pinned to their values at 647 and 649. The $q$-valuations are always zero. The contributions from $S$ are bounded while both weighted counts grow, and coprimality forces the outside factors to differ.

**CONDITIONAL on integer abc.** For every $\epsilon>0$ the primitive triples give
$$
 \operatorname{rad}(A(z_k)B(z_k))
 \ \ge\ (B(z_k)/K_\epsilon)^{1/(1+\epsilon)}/(2q).
$$
Here $\operatorname{rad}$ multiplies the distinct prime divisors and $K_\epsilon$ is the conjectural abc constant. The elementary new-prime assertion above needs no conjecture. These evaluations count paths with a weight on backward steps. The ordinary path count is the specialization at zero. Compare the [concurrent determinant and marked-packing constructions](../two_history_tournament_abc_fixed_point_20261130/README.md), which put the repeated factor on different polynomial observables, and [Ellenberg's abc formulation](https://arxiv.org/abs/math/9909098).
