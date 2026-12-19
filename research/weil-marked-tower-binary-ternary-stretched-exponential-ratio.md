# Binary-start towers dominate ternary-start towers at a stretched-exponential rate

In the one-tag mixed-radix tower, write (L/2^h\to x\in(3/2,2)) as (h\to\infty), and condition on height (h), the largest possible height in this size band. Let (N_2,N_3) count arity-type multisets with binary and ternary first merge, respectively. Set (\rho>1) by (\zeta(\rho)=2), (\beta=\rho/(1+\rho)), and

    A = Γ(ρ)ζ(ρ+1)/(−ζ′(ρ)),
    C = (1+ρ) (A/ρ^ρ)^(1/(1+ρ)).
Then

    log(N₂/N₃) =
      [C ((x−1)^β − (x−3/2)^β) + o(1)] · 2^(hβ).
In particular the binary start has probability tending to one under uniform sampling of these **nested arity-type multisets**, even though the ternary start is feasible throughout this range. This answers the [nested-bank sampling question](https://app.slack.com/archives/C0CR5PHT4LR/p1797691627321839?thread_ts=1797690445.034799&cid=C0CR5PHT4LR). It is not the uniform one-level partition model or a statement about uniformly sampled isomorphism classes of arbitrary groups.

## Padding is a colored additive partition

By [the exact binary/ternary census](https://github.com/eliottcassidy2000/math/blob/e15fb9173ac8de3ac82a03d46f7ab2436fd574a7/research/hardy-marked-tower-one-tag-height-gaps-and-census.md), an (m)-start, for (m=2,3), leaves (n=L-m2^{h-1}) padding leaves. Part size (j) has one color for each ordered factorization into arities at least 2; delete the singleton color and the finitely many compulsory parked colors ((m),(2,m),\ldots). The coefficient at any (n) lies between the all-color coefficient and the coefficient of the fixed product deleting the singleton and *all* colors ((2,\ldots,2,m)) at all lengths. This comparison avoids requiring any uniform remainder for the moving exclusions.

Write (a(j)) for the ordered-factorization count. The classical [Kalmár asymptotic, as given in Hwang's primary paper](https://www.sciencedirect.com/science/article/pii/S0022314X99924678), is (sum_{j\le u}a(j)\sim u^\rho/[-\rho\zeta'(\rho)]). The deleted dyadic sequence removes only (O(\log u)) colors, so the same asymptotic holds in both bounding products.

## Logarithmic coefficient estimate, with exact rather than cumulative sizes

For either fixed product (P), partial summation gives

    Σ_j a(j)e^(−tj) ~ [Γ(ρ)/(−ζ′(ρ))] t^(−ρ).
Expand (log P(e^{-t})=\sum_{\ell\ge1}\ell^{-1}\sum_j a(j)e^{-t\ell j}). The corresponding uniform (O(t^{-\rho})) Laplace bound gives dominated convergence in the (ell)-sum and hence (log P(e^{-t})\sim A t^{-\rho}). The same calculation with (j,j^2) weights yields (-d\log P(e^{-t})/dt\sim \rho A t^{-\rho-1}) and (d^2\log P(e^{-t})/dt^2\sim \rho(\rho+1)A t^{-\rho-2}).

For the upper coefficient bound choose (t=(\rho A/n)^{1/(\rho+1)}) in ([z^n]P(z)\le e^{tn}P(e^{-t})). For the lower bound use the independent geometric multiplicities with Boltzmann parameter (t=(\rho A/((1-\varepsilon)n))^{1/(\rho+1)}), for fixed small (arepsilon>0). Their total has mean ((1-\varepsilon+o(1))n) and standard deviation (o(n)) by the two derivative estimates. Hence some integer (j) in ([(1-2\varepsilon)n,(1-\varepsilon/2)n]) has probability (gg 1/n). This yields coefficient at (j) at least (e^{tj}P(e^{-t})/O(n)). To reach (n) exactly, add a fixed multiset of reserved coprime sizes; in the (m=2) lower product use sizes 3 and 4, and in the (m=3) lower product use 2 and 5. Every sufficiently large difference (n-j) has such a representation and the extension is injective. Letting (arepsilon\to0) gives (log [z^n]P(z)=(C+o(1))n^\beta) for both bounding products. Thus it holds uniformly for the moving exclusions as well. Subtract the estimates at the two padding sizes to obtain the ratio.

The saddle here counts **additive multisets of multiplicatively generated types**. The multiplicative Kalmár rate enters as the number of colors at an additive size. None of these estimates address stabilization or cycles for general automorphism towers.
