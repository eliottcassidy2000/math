# A000568: connected Dynkin-root clusters and a primitive-necklace Euler product

The [divisor Dynkin recursion](https://github.com/eliottcassidy2000/math/blob/2e2e48e4d6b99bfdd0a7d5457e8deafbf19d3dbd/research/a000568-divisor-dynkin-root-recursion-level11.md) and [Euler's Gallai prime-quotient recursion](https://github.com/eliottcassidy2000/math/blob/0d04e97131367c5308a86adc280be54152e60373/research/euler-a000568-gallai-prime-quotient-recursion.md) have a common generating object. Let A(x)=sum a_n x^n with a_0=1. There are two distinct ways to take its logarithm.

## Connected phase-root clusters

Give a vertex the odd positive weight a, internal weight v_a=2^((a-1)/2)/a, and pair interaction w_ab=2^gcd(a,b). The Davis–Harary Burnside formula is exactly

    A(x)=sum_{k>=0} 1/k! sum_(a1,...,ak odd) x^(sum a_i) prod_i v_ai prod_(i<j) w_aiaj.

At every pair retain either the empty interphase register or a nonempty subset of its gcd(a,b) relative-phase bits. Thus w_ab=1+f_ab, f_ab=2^gcd(a,b)-1. Expanding across all pairs counts arbitrary graphs on the cycle-vertices, where an edge carries a nonempty phase subset. Since components are independent, the ordinary labeled-set exponential formula on the cycle-vertices gives the exact identity

    log A(x)=sum_{k>=1} (1/k!) sum_(a1,...,ak odd) x^(sum a_i)
             prod_i v_ai sum_{G connected on [k]} prod_(ij in E(G)) f_aiaj.

This is a weighted formal identity, not an assertion that these clusters are the same as strongly connected tournaments. The cycle-vertex root diagrams now have a genuine connected-component operation. Every edge weight itself decomposes through common primitive divisors as f_ab=2^(sum_{j|a,b} phi(j))-1. The recursive seed is the one-vertex cluster at each odd a, and the dependent corrections are connected phase supports. One may compute a connected weight from all weights by subtracting partitions: for a fixed labeled set R and root v,

    C(R)=W(R)-sum_(v in S proper subset of R) C(S) W(R-S),

where W(R)=prod_(i<j in R) w_aiaj and W(empty)=1. This is the cut version of the same exponential identity.

## Primitive necklaces and exact integer product

Every tournament has canonically ordered strongly connected components (the condensation is a transitive tournament). Let S(x) be the series counting nonempty strongly connected tournament classes including the single vertex. Then A=1/(1-S). Therefore log A=sum_{r>=1} S(x)^r/r. A word of r strongly connected classes has a primitive cyclic period t dividing r; the number of linear presentations of its primitive necklace is t, so after division by r its contribution is 1/(r/t). If b_m counts primitive necklaces of strongly connected tournament classes of total vertex weight m, this proves

    A(x)=prod_(m>=1) (1-x^m)^(-b_m),
    log A(x)=sum_(m>=1) b_m sum_(q>=1) x^(mq)/q.

Equating the two expressions yields a direct integer comparison between the Dynkin-root connected phase clusters and the primitive cyclic necklaces of actual strongly connected tournament structures:

    g_n=n [x^n] log A(x)=sum_(m|n) m b_m.
    b_n=(1/n) sum_(d|n) mu(n/d) g_d.

The b_n are nonnegative integers for a structural reason, not an observed divisibility. This makes the Euler product and old Zsigmondy primitive-appearance viewpoint precise. A new primitive necklace need not be a new prime tournament: for instance two different strongly connected classes can form a primitive word. Conversely a single strongly connected class is a primitive one-letter necklace. The Euler factors are not the Fourier Euler factors of the level-11 newform; the comparison is between primitive cyclic objects after two different symmetry decompositions.

## Reading the first terms

The first twelve terms (n=1,...,12) compare as follows:

    a: 1,1,2,4,12,56,456,6880,191536,9733056,903753248,154108311168
    s: 1,0,1,1,6,35,353,6008,178133,9355949,884464590,152310149735
    b: 1,0,1,2,8,43,398,6413,184596,9540998,894012628,153204356304

The first three nontrivial b values can be read without enumerating orientations. At weight3 there is only the single triangle (the singleton triple is a repetition). At weight4, one strongly connected four-point class and the primitive word singleton-triangle contribute two; at weight5 six strongly connected five-point classes plus singleton-four and singleton-singleton-triangle give eight. At prime total weight 11, the only possible repetition is the all-singleton cycle, so g11=1+11 b11. The previously named level-11 prime does therefore mark a primitive comparison in this Euler product, but it does not make the newform coefficient equal to an orbit count.

This combines the two structural decompositions of A000568 into one exact relation. It does not solve the separate classification of new prime quotients at arbitrary order.
