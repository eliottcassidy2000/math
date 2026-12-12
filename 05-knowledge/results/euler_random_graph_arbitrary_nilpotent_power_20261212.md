# The graph nilpotence exponent for every fixed power bound

The [fourth-power census](hadamard_random_graph_fourth_power_zero_eightfold_limits_20261212.md) is one case of an all-power theorem. For a uniform labeled graph with mod-two adjacency A, fix an integer L>=1. Then

    Pr(A^L=0) = Theta(2^(-(n² - (L mod 2)*n)/(2L))).

The ratio to this power has a positive finite limit in each size residue modulo 2L. Thus 1/8 is precisely the fourth-power case of 1/(2L), and the disappearance of the linear term is precisely the even-power case. No asymptotic with growing L is asserted.

## One symplectic reduction works at all powers

Put c=1, h=ceil(L/2). In odd order split off the norm-one line c, leaving symplectic W. Write A in the form A c=d and A w=S w+Omega(d,w)c where S is alternating self-adjoint on W. All moments Omega(d,S^j d) vanish by alternation of the power forms. Consequently A^j c=S^(j-1)d for j>=1. The W block of A^L is S^L plus
    sum_(i+j=L-2) S^i d (S^j d)*,
with the sum empty when L=1; the cross block is S^(L-1)d. At L=1 the displayed formula is just the initial block decomposition. For L>=2 one obtains the power formula by multiplying and discarding every excursion that sandwiches a vanished moment.

In even order use the symplectic form Omega with matrix I+cc^T and put S=(I+cc^T)A. Then A=S+c(Sc)*, with star taken in Omega. Again all moments Omega(c,S^j c) vanish, so A^j c=S^j c, and terms with two rank-one factors vanish when a power is expanded. The correction A^L-S^L is exactly
    sum_(i+j=L-1) S^i c (S^(j+1)c)*.

For a symmetric matrix diag(A^(2h))=A^h c, so A^L=0 necessarily gives A^h c=0. In the odd formula this is S^(h-1)d=0, and in the even formula it is S^h c=0. Each condition kills all the listed corrections: at least one exponent in each term reaches the corresponding threshold. The odd cross term vanishes as well. Therefore the exact tests are:

    odd:  S^L=0, d in ker S^(h-1);
    even: S^L=0, c in ker S^h.

In odd order the diagonal-zero-square subcase is d=0; in even order it is Sc=0. There is also an exact filtered transfer: for 0<=j<=h-1, the number of odd-order graphs with A^L=0, A^(j+1)c=0 and Ac!=0 is (2^(2m)-1) times the number of even-order graphs on 2m vertices with A^L=0 and A^j c=0. Both count the same S and one nonzero marked vector in ker S^j, free on the odd side and prescribed on the even side. The case L=4,j=1 recovers the earlier identity.

## Exact orbit sum and limiting Gaussian

Write n=2m+epsilon, epsilon in {0,1}. Use half-column lengths s_1>=...>=s_L>=0 with sum m and s_(L+1)=0. With P_j=product_(i=1..j)(1-4^(-i)), the [paired-chain centralizer](hadamard_alternating_square_zero_root_fibers_centralizer_20261212.md) gives each shape mass

    2^(2m²-2 sum s_i²) P_m / product_i P_(s_i-s_(i+1)).

For odd n multiply by 2^(2 sum_(i<=h-1) s_i). For even n multiply by (2^(2 sum_(i<=h) s_i)-1)/(2^(2m)-1). These are exact finite graph counts, not model probabilities. For Z (zero diagonal of A²) replace the respective marks by 1 and (2^(2s_1)-1)/(2^(2m)-1).

Set m=L a+rho, s_i=a+x_i, so sum x_i=rho. The orbit exponent minus binom(n,2) gives the stated quadratic exponent after adding the mark. More explicitly put p=L mod 2 and D(x)=product_(i<L) P_(x_i-x_(i+1)). After scaling by the claimed power, the limits are sums over weakly decreasing integer x of fixed sum rho. Their summands are 2 to the following exponents divided by D(x):

    even n: 2rho²/L - 2 sum x_i² + 2 sum_(i<=h) x_i - 2h*rho/L;
    odd n:  2rho²/L - 2 sum x_i² + 2 sum_(i<=h-1) x_i
            - 2(h-1)*rho/L + (1-p)/(2L).

Positive Gaussian domination gives convergence: the P factors are bounded uniformly away from zero at fixed L, and P_m/P_(s_L) tends to one on every fixed x. The even mark ratio differs from its pure power by a factor tending to one. Every residue has an admissible x and hence positive limit. In the same way the fraction of nilpotent-power graphs with zero diagonal of the square is Theta(2^(-(h-1)n/L)).
