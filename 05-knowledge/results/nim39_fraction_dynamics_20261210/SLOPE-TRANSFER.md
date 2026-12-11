# Remembering the Collatz slope strengthens the uniform plane-survival bound

The usual block estimate takes the most favorable affine section independently at every depth. The number of odd steps during one surviving block constrains which section can start the next one. Keeping just the odd slope modulo a power of two turns those constraints into an explicit positive operator. No independence of successive blocks is used. [Four-section inequality](PARITY-ENERGY.md) · [Affine orbits and exhaustive energies](SECTION-SEARCH.md)

Fix a block width $h\ge3$, $N=2^h$. Record the starting slope $a$ modulo $N/2$, identifying signs. There are $N/8$ states, represented by odd $1\le a<N/4$. For $F(x)=Q_h(ax+b)$ let $L_{a,b,m}$ count successful ordered triples at this width whose distinguished first address $x$ has output of Hamming weight $m$. Four addresses are used, with the last the XOR of the other three. For a positive vector $v$ on slope states put
$$
 (Rv)(a)=\max_{0\le b<N/4}N^{-3}\sum_{m=0}^h L_{a,b,m}\, v([a3^m]).
$$
The 16 binary-affine input symmetries reindex the addresses and keep the output at each chosen corner. They preserve the entire vector of counts after this reindexing, and their slopes have the same state. Thus the displayed range of offsets and slopes covers every ordinary-affine section.

**PROVED.** If $Rv\le\rho v$ componentwise, then for any precision $H$ and any odd slope and intercept the success probability is at most $(\max v/\min v)\rho^{\lfloor H/h\rfloor}$. In a successful low block, fix its four input prefixes. At each upper input the new section has slope $a3^{m_i}$, where $m_i$ is the weight of that corner's output prefix. The general four-section Hölder inequality bounds the conditional survival by the geometric mean of the four section bounds. Their arithmetic mean bounds this from above. When summed over successful low triples, all four distinguished corners have the same law by permutation symmetry of the two zero-XOR conditions. Consequently the new bound is precisely at most $R$ applied to the old one. Start the remainder block with the constant bound one, dominate it by $v/\min v$ and iterate.

In particular suppose the ordinary block maximum is attained in a single slope state $a_*$, and $[3a_*]\ne a_*$. Then $M_{2h}<M_h^2$ strictly. A nonmaximizing low block gives strict inequality immediately. In a maximizing one every input is represented among the successful triples (take a repeated pair); some input has output weight one because the section permutes all addresses. Its forced upper slope is nonmaximizing. Its positive contribution to the arithmetic mean supplies strict loss. This explains why a maximizing parameter can lift to the next width without saturating the *product* bound on two blocks.

For exact enumeration put $D_d(x)=F(x)\oplus F(x\oplus d)$ and $c(d,s)=\#\{y:D_d(y)=s\}$. The number of successful triples with first corner $x$ is $\sum_d c(d,D_d(x))$. Summing these degrees over $x$ of each output weight gives the row $L$. Opposite top-bit partners of $x$ have the same degree, and their two output weights differ by one. The replay checks that each row sums to the original unweighted energy. Floating point chooses a candidate positive vector. A final comparison using only integers takes the maximum of $(Rv)(a)/v(a)$; the rational certificate applies whether or not the vector is optimal.

From the repository root, compile the program as in the exhaustive section note, then use for instance:

    /tmp/nim39-section-search --slope-rows 10 /tmp/nim39-slope-rows-10.dat
    python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/slope_bound.py 10 /tmp/nim39-slope-rows-10.dat

The row file is a reproducible intermediate and grows with the chosen width. An incomplete file is rejected.

**FINITE-EXACT certificates.** Each fraction below is a permissible $\rho$. The exponent is $-\log_2(\rho)/h$; only the final display is rounded.

| Block width | Slope states | Positive-vector certificate | Exponent |
|---:|---:|---:|---:|
| 8 | 32 | 1,771,872,582,409 / 20,448,544,817,152 | 0.441081427 |
| 9 | 64 | 1,510,226,296,999 / 30,369,080,410,112 | 0.481085175 |
| 10 | 128 | 161,121,801,080,319 / 5,723,601,999,233,024 | 0.515069973 |
| 11 | 256 | 358,959,068,092,403 / 22,797,325,898,350,592 | 0.544445587 |
| 12 | 512 | 490,434,879,042,123 / 56,284,867,809,247,232 | 0.570211809 |

Already the 11-bit transfer exponent exceeds the scalar 12-bit exponent $0.537122055\ldots$. Thus extra precision and retaining the slope give measurably different gains. These certificates bound all sections, including the four different sections that occur above a single successful plane.

## A four-corner transfer retains exactly the Hölder weights

**PROVED.** For positive slope weights $v$, put $w_m=v([a3^m])^{1/4}$. For each section $F(x)=Q_h(ax+b)$ define $w(x)=w_{\mathrm{wt}(F(x))}$ and
$$
   (Uv)(a)=\max_b\ N^{-3}\sum_{d,s}
       \left(\sum_{x:F(x)\oplus F(x\oplus d)=s} w(x)w(x\oplus d)\right)^2 .
$$
Expanding each squared bucket sums the product of the four corner weights over exactly the successful ordered triples. Thus $U$ keeps the geometric mean in the four-section Hölder bound. It is monotone and positively homogeneous and $U(v)\le R(v)$ by arithmetic-geometric means. The argument above gives an all-precision bound $(\max v/\min v)\,\rho^{\lfloor H/h\rfloor}$ whenever $U(v)\le\rho v$. If $U(v)\ge\lambda v$ as well, then every positive-vector certificate at this width has factor at least $\lambda$. Indeed for a candidate $z>0$ with $U(z)\le\sigma z$, bound $v$ above by a multiple of $z$ and iterate, obtaining $\lambda^n v\le C\sigma^n z$. This lower bound concerns the transfer method; it is not a lower bound on native plane counts.

To certify a width, choose the fourth roots of the weights to be positive integers. The earlier row counts give exact arithmetic-mean upper bounds for every intercept. Selected intercepts with high bounds are then evaluated using the squared-bucket formula. For each slope take the largest of the selected exact scores and the arithmetic upper bounds for **all** unselected intercepts. The largest resulting ratio across slopes is a rigorous upper certificate. The smallest of the per-slope largest *evaluated* ratios gives a lower certificate. Floating-point policy iteration selects weights and offsets; the two comparisons are exact integers, independent of that choice. The small replay compares the squared buckets with explicit enumeration of every ordered triple using nonconstant weights.

    c++ -O3 -std=c++17 05-knowledge/results/nim39_fraction_dynamics_20261210/section_search.cpp -o /tmp/nim39-corners
    /tmp/nim39-corners --slope-rows 5 /tmp/nim39-corner-small.dat
    python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/corner_bound.py 5 /tmp/nim39-corner-small.dat /tmp/nim39-corners --verify-small
    /tmp/nim39-corners --slope-rows 12 /tmp/nim39-corner-large.dat
    python3 -B 05-knowledge/results/nim39_fraction_dynamics_20261210/corner_bound.py 12 /tmp/nim39-corner-large.dat /tmp/nim39-corners

**FINITE-EXACT + PROVED all-depth consequence.** At width 12, 24,831 of the 524,288 affine-section rows were evaluated with joint corner weights; the other rows were certified by the arithmetic bound. The second chosen vector gives
$$
 \frac{6272085246238717162727751239}{728155421560567438196344881152}
 \ \le\ \inf_{v>0}\max_a\frac{(Uv)(a)}{v(a)}\ \le\
 \frac{6758294412586720151148119231}{784543192894027160864121946112}.
$$
Consequently the uniform survival exponent is at least $0.57158748885$ at all precisions. The largest exponent attainable using this particular twelve-bit slope transfer lies below $0.57159645352$. Changing the corner inequality, the state, or the block width changes the optimization problem.
