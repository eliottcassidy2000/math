# Recovering the shell counts from signed errors on shared returns

**PROVED with the truncated circle formula.** From one large block
of the actual four-count readings on the
[adaptive all-depth returns](torus-hardy-exceptions.md) one can
recover **every integer** $r_2(m)$ for $m\le R^{1/3-\epsilon}$
by a linear average followed by rounding and divisor inversion,
for any fixed $\epsilon>0$ and all sufficiently large $R$.
Here $R$ is radius, not squared radius. No angular independence
or effective irrationality measure is needed.

There is an asymptotic rigidity consequence for comparison models.
An edit invisible in the first absolute mean on these roots cannot
simultaneously edit the physical shells and use the edited list in
the dual truncated formula. This addresses the distinction between
the [physical countermodel](torus-hardy-shells.md) and the
[integer spectral countermodel](../05-knowledge/results/cassidy_concentration_20261229/INTEGER.md).
A pointwise bound on the true readings remains **OPEN**.

## One coefficient at a time

Use $I=(J,2J]\cap\mathbb Z$, $R=(\delta J)^{2/3}$,
$x_j=(\delta j)^{4/3}$ and the signed reading
$$
 Y_j=\frac{160000N(x_j)-2000N(80x_j)-80N(2000x_j)+N(x_{8000j})}
              {160000 x_j^{1/4}},\qquad e(t)=\exp(2\pi i t).
$$
Take $D$ to be the shared returns in $I$ or the adaptive set.
More generally one may require any $L=o(\log R)$ initial depths
to be shared returns, provided $|D|=J R^{-o(1)}$. This density
condition for a dyadic block was proved for the adaptive choice.
The indicator, restricted to $I$, has an
[interval and character expansion](torus-hardy-shared-chain.md#selecting-a-shrinking-union-of-angular-intervals)
of total absolute coefficient sum $R^{o(1)}$.

Set $K=\lfloor R^{3/2}\rfloor$. For all $1\le m\le K$ we have
$$
 \boxed{\displaystyle
   2\pi e(3/8)\,\mathbb E_D[Y_j e(-\sqrt{mx_j})]
          = b(m)m^{-3/4}+O(R^{-1/4+o(1)}) ,}                         \tag{1}
$$
where
$b(m)=r_2(m)-r_2(m/80)-r_2(m/2000)+r_2(m/160000)$ with zero
on nonintegral arguments. The error is uniform in $m$.
Formula (1) holds verbatim if $Y,b$ are replaced by any readings
and coefficients satisfying $|b(n)|\ll_\eta n^\eta$ for every
$\eta>0$ and the following expansion on $D$,
$$
    Y_j=\frac1\pi\sum_{n\le K} b(n)n^{-3/4}
         \cos(2\pi\sqrt{nx_j}-3\pi/4)+E_j,\qquad
         \mathbb E_D |E_j|\le R^{-1/4+o(1)}.                          \tag{2}
$$
For the actual disk, (2) holds even pointwise by
[Popov (1.5)–(1.8)](https://doi.org/10.1070/IM8341).
Use cutoff $\lfloor K/q\rfloor$ at dilation $q$. The normalized
remainder is $O_\eta(R^{-1/2}K^\eta+R^{1/2+2\eta}K^{-1/2})$.

To prove (1), multiply out the cosine. Only the positive frequency
$n=m$ contributes a constant and its phase is canceled by $e(3/8)$.
For $h=\pm\sqrt n-\sqrt m\ne0$, the
[second derivative test](torus-hardy-moments.md#reading-all-depths-from-the-root)
with an arbitrary linear twist on any subinterval gives
$$
 |\mathbb E_D e(h\sqrt{x_j})|
       \le R^{o(1)}\left(\frac{\sqrt{|h|}}R+
                                 \frac1{\sqrt{R|h|}}\right).
$$
The first term summed against the absolute coefficients costs
$R^{-1+o(1)}K^{1/2}$. For the second use
$$
    \sum_{\substack{n\le K\\ n\ne m}}
       \frac{n^{-3/4}}{|\sqrt n-\sqrt m|^{1/2}}\ll\log(2K).
$$
For $n<m/2$ sum $m^{-1/4}n^{-3/4}$. For $m/2\le n\le2m$
the bound is $O(m^{-1/2}|n-m|^{-1/2})$ per term. Above $2m$
sum $O(1/n)$. The plus frequencies cost at most a logarithm
as well. Thus the second term costs $R^{-1/2+o(1)}$.
Balancing $K^{1/2}/R$ against $R^{1/2}/K^{1/2}$ explains the
choice of $K$ and proves (1).

Multiply the real part of (1) by $m^{3/4}$. Through
$m\le R^{1/3-\epsilon}$ the absolute error is at most
$R^{-3\epsilon/4+o(1)}<1/2$ eventually. Round to get $b(m)$.
The inverse of the two finite differences is the finite sum
$$
       r_2(m)=\sum_{\substack{a,c\ge0\\80^a2000^c\mid m}}
                          b(m/(80^a2000^c)).
$$
It follows by separate telescoping in $a$ and $c$.
The signed readings and their index phases are essential to this
argument. Retaining just the histogram of their sizes discards the
correlation in (1).

## Rigidity and its limit

Suppose a single other shell list $r'$ is used both to form
$N'(x)=1+\sum_{n\le x} r'(n)$ and as the dual coefficients
after applying the same filter. Assume (2) for its readings and
filtered coefficients with the same subpower coefficient bound.
If $\mathbb E_D |Y'_j-Y_j|\to0$ even along a subsequence of
blocks, subtract (1) for each fixed $m$. This gives $b'(m)=b(m)$
and hence $r'(m)=r_2(m)$ for every $m$. For this qualitative
conclusion an $o(1)$ mean remainder in (2) already suffices.

In particular the sparse physical edits in the
[shell construction](torus-hardy-shells.md#cost-and-the-surviving-peaks)
have power-saving mean difference even after the subpower density
loss for $D$, so they cannot satisfy (2) with their edited
coefficients. Conversely the
[integer spectral example](../05-knowledge/results/cassidy_concentration_20261229/INTEGER.md)
has a summatory coefficient change $O(x^{1/4-1/200})$.
If its observable were replaced by that actual cumulative count,
the normalized filtered difference would tend to zero uniformly.
It too cannot then satisfy (2) with the edited dual list. This
does not contradict either construction. The spectral example
allows a unit of extra normalized error at large cutoffs and
uses a separate observable.

Recovery of low modes does not estimate the rare-root sum
in [the Hardy criterion](torus-hardy-exceptions.md#two-equivalent-targets-for-the-rare-roots).
For example, on one block, changing a single reading by $R^{1/8}$
alters the left side of (1) by $O(R^{-11/8+o(1)})$, below its
precision. This last perturbation is a sensitivity test on data
alone. It is not claimed to arise from a consistent shell list.
