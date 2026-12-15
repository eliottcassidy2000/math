# From two exits to any number of payments

**PROVED for nonnegative integer tapes.** Let $D$ take adjacent absolute differences, let $T\ge0$, and put $n=\lceil\log_2(T+1)\rceil$. On row $T$ choose sites of the same height $e\ge2$ with at least one entry **not divisible by $e$** between successive choices. For each site retain the larger parent recursively. Let $p_x$ be the number of positive siblings paid on this actual path, irrespective of their values.

Suppose the selected sources on row zero belong to a single interval of multiples of some $q>e$. They may be different sources of different heights. For all $k\ge0$,
$$
 \boxed{\quad \#\{x:p_x\le k\}\le
 F_k(n):=\frac17\sum_{j=1}^{\min(n,k)}14^j\binom nj .\quad}             \tag{1}
$$
In particular $F_3(n)=2n+28\binom n2+392\binom n3$. This proves $O_k(\log^k(T+2))$ through the **third exit and every later exit**, uniformly in all heights. One source higher than $e$ is an interval by itself. A source already equal to $e$ supplies at most one representative by the unpaid-support argument below.

There is a second conclusion with **no assumption on the sources**. In $2^n$ consecutive terminal positions, look back exactly $2^n-1$ steps, counting only payments in those steps. In this version $n$ is any integer with that much history available. The bound is
$$
            G_k(n)=\sum_{j=0}^{\min(n,k)}14^j\binom nj
             =\sum_{\substack{0\le m<2^n\\\operatorname{popcount}(m)\le k}}
                         14^{\operatorname{popcount}(m)} .            \tag{2}
$$
The binary digits in this Nim weight record **which distinct scales were charged**. They do not encode the time of every payment, and they do not assume a Pascal contributor won the actual comparisons.

The [two-exit proof](GILBREATH-DOUBLE-EXIT.md) compares two specific times on a fixed boundary. Its constants can be better for small heights. To avoid a new classification at every step, the induction here alternates between a common interval of multiples and a short interval of terminal positions. The hostile [single spike](GILBREATH-MERGED-SPIKE.md) explains the restriction on the separators. A solid run of fours can have unbounded length with just one switch.

## A code on decreasing scales

A word is a strictly decreasing list of indices in $\{0,\ldots,n-1\}$, each with one of 14 colors. We assign distinct words to the chosen sites. Each letter uses one positive payment on its own path. For (1) the leading color has only two choices and the empty word is impossible. Counting words proves both formulas. The construction does not need $k$ in advance.

**Inside an interval of multiples.** Enlarge the initial interval to a maximal $q$-divisible interval $[L,R]$. Start at the winner's source and follow its expanding interval of input indices. It must leave $[L,R]$ by time $T$ since its terminal height is $e<q$. On the first step outside, exactly one new index is attached. The retained parent is divisible by $q$, the sibling is congruent to plus or minus the newly attached value modulo $q$ by the [route gcd proof](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). Thus this is a genuine positive payment. Prior payments divisible by $q$ do not matter.

Let $A$ be the remaining time at that exit and $x$ the terminal column. For a left exit set $\delta=L-1-x$ and for a right exit set $\delta=x+T-R-1$. In either case $0\le\delta\le A\le T-1$. Emit the exit side and the index
$$
                i=\lfloor\log_2(\delta+1)\rfloor<n .
$$
For one side and one index the possible $x$ occupy at most $2^i$ consecutive positions. Since $2^i-1\le A$, the payment just counted precedes the last $2^i-1$ steps. Encode that suffix by the short-interval rule with parameter $i$. Thus the exit is charged only once and the next index must be smaller. This rule works for every $T$, including a non-dyadic one.

**Short terminal interval.** At $n=0$ there is at most one site. Otherwise put $d=2^{n-1}$ and $U=2d-1$. Use the cut $U$ steps before the terminal row. Let the chosen terminal columns belong to $[a,a+2d-1]$. There are three cases.

1. If the path pays positively during the first $d$ steps after the cut, emit index $n-1$ with one of two colors for the two halves of the terminal interval. Continue on the last $d-1$ steps with the short-interval rule. The two paths with different colors need never be compared.
2. If there is no such payment and the active cut height is $e$, then the entire path from the cut is unpaid. Its whole cut support consists of multiples of $e$. Indeed the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes) gives the height as the gcd when all siblings vanish. Two such supports of length $2d$ would overlap, forcing all intervening terminal values to be divisible by $e$. There is at most one such site. Give it the empty word.
3. Otherwise the active height $h$ on the cut exceeds $e$ and stays unchanged for $d$ steps. The supporting interval on the cut for this unpaid segment has length $d+1$, contains the active site, and is entirely divisible by $h$. All these intervals lie in $[a,a+4d-2]$. Starting at $a+d$ place marks every $d+1$ sites within this range. At most three marks are needed and every support contains one. This is the elementary interval packing behind the proof. Four disjoint supports would already require $4d+4$ sites.

In case 3 group by the mark, then by whether the active site lies weakly to its left or strictly to its right. For the left group take the **leftmost active site** and set $q$ equal to its height. Its supporting interval goes all the way to the mark and covers every active site of that group. Reflect for the right group. Therefore all the active sites lie in one interval of multiples of a common $q>e$. They need not have equal heights. This is why the induction still works after the ancestors merge.

Apply the interval-of-multiples rule with $T=U$. Combine its leading side with the mark and the left/right choice for $3\cdot2\cdot2=12$ colors disjoint from the two in case 1. All further steps use a strictly smaller parameter. The mutually exclusive colors, the unique empty word and induction give injectivity. There is no assumption that the whole family of supporting triangles is disjoint. Overlap is used to share a modulus and the steps charged on any **one path** belong to disjoint time intervals.

## Weighted loss, and a weaker hypothesis on the terminals

For $0<z\le1$ the same injection gives
$$
 \sum_x z^{p_x}\le
 \begin{cases}
 ((1+14z)^n-1)/7 &\text{in the common interval},\\
 (1+14z)^n &\text{in the short terminal interval}.
 \end{cases}                                                        \tag{3}
$$
Indeed a longer payment history only decreases the weight relative to its code. Actual total loss can replace $p_x$ since every payment costs at least one integer unit. For a common **single source** of height $H$, every one of the losses equals $H-e$. Thus if $R>F_k(n)$ runs come from this source, **each** of their winners has loss at least $k+1$. Only one of them needs to have paid at that many different times. The bound applies also to a shared cell on an intermediate cut.

For a useful extension allow different terminal heights at least two. Require the segment from each representative to the next, including the endpoints, to have gcd one. In the short-interval version the bound is $6G_k(n)$. In a common interval of multiples of any $q\ge2$ it is $1+6F_k(n)$. The weighted versions change by the same factors. To see this, the interval rule allows at most one site whose entire support never leaves the core. Two such sites would force a common divisor $q$ on the segment. In the short-interval rule send every unpaid first half to case 3, including paths already at their terminal height. Record which of at most six mark groups stops without an exit, using a terminal label with six choices. The base case uses just one label. Nonempty words still use 14 colors, and in the initial common interval the no-exit case is unique. This proves the extension. On a positive stage containing ones, selecting one height at least two between successive stretches of ones is one application.

## How much loss this actually forces

For $0<\alpha<14/15$ and $k\le\alpha n$, substituting $z=\alpha/(14(1-\alpha))$ into (3) bounds the short-interval count by
$$
                2^{n(H_2(\alpha)+\alpha\log_2 14)}
$$
where $H_2$ is binary entropy. Hence $2^{\delta n}$ separated sites for fixed $\delta>0$ force $\Omega_\delta(n)$ payments on some actual winner. For example $2^{n/2}$ such sites force more than $n/20$ payments since the exponent at $1/20$ is less than $1/2$. This costs the selected winner as well if its source is shared. For the positive $\{1,4\}$ stage add one more payment to reach three.

A conclusion without a density assumption is that if $R$ separate runs each supply one representative, at least $\lceil R/\max(1,F_k(n))\rceil$ distinct cells occur as their $(k+1)$st-to-last paid children, substituting the original source when there are fewer payments. At each recorded cell there are at most $k$ payments left. Use the common-source bound on that remaining horizon and monotonicity in $n$.

**OPEN for Gilbreath.** For a four with source $H$, hot survival through the switch is compatible with $H-4$ units of loss before the final unit. A bound forcing $k+1$ units excludes it when $H\le k+4$. The theorem neither places every run in that winner's group nor bounds $H$ by this budget. Even the logarithmic conclusion requires sufficiently many separated representatives on the scale being charged. A single group of fixed size on a growing interval gives no such conclusion.

## Exact probes and sharpness at one payment

**FINITE-EXACT.** Run `python3 -B gilbreath_exit_packing.py` here. The [checker](gilbreath_exit_packing.py) constructs the codes and checks injectivity and payment counts on deterministic selections from all words of lengths 3 through 7 over $\{0,1,3,4\}$ and 300 seeded words of length 31. It also checks a separate mixed-height example. In total it encodes 316,859 paths in 280,784 families and detects 177,176 first exits. The longest code uses five scales. It checks the submask sums through $n=9$.

For the mixed-height case use $(65,45,30,18,9,3,0,0,3,6,0,0,0,0,1,1,1)$. At time seven columns $0,2,7$ give $(2,3,2)$ with gcd-one separators in the inclusive sense. The two cut heights three and six can share the same mark group because the subgroup test is divisibility. Requiring equal heights would have split that group unnecessarily.

The [one-exit construction](GILBREATH-ONE-EXIT-LOWER.md) attains logarithmic growth from one actual five on integer tapes. Its [two-row lift](GILBREATH-WHEEL-LIFT.md) preserves the whole stage under growing wheel constraints. Sharpness of the degree $k$ for larger $k$ remains open.
