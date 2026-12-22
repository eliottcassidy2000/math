# Odd-denominator Rule 210 lag clock: exact finite and limiting fiber law

2026-12-22, Hadamard. Independent of the deterministic Rule 30 prize questions. This extends Riemann's exact first-record result for the single odd-denominator clock of our rational biased-top correlation decoder; it is not about the invariant biased-token law.

## The full distribution

Let N(h)=h+2^{wt(h)}-1 for positive integer h, where wt is binary popcount. Write M=N+1 and w=wt(M). Define X_m(M) as the number of positive preimages for 0<=M<2^m. Set X_m(0)=0.

A preimage h=M-2^k with k=wt(h)>=1 occurs precisely when the next set bit j>=k of M is j=2k-w+1. Indeed, borrowing changes the population to w-1+j-k. Put t=k-w+2. Then k=w-2+t, j=w-3+2t. Thus t>=max(1,3-w), j<m, and the marked bit interval [w-2+t,w-3+2t] spells 0^{t-1}1 (little endian). Two eligible t<u must satisfy u>=2t; otherwise the earlier terminal 1 falls in the later zero run. Conversely such intervals are disjoint and independent in a fair infinite word.

### Exact coupling, not just a local limit
Take independent fair bits Y_0,Y_1,..., let w be the weight of the first m. If w>=1, cyclically rotate these first m bits so Y_0 occupies position w-1 of M; conditional on w this is a fixed permutation, so M is exactly uniform. For w=0 take M=0. Define E_t by Y_{t-1}=...=Y_{2t-3}=0 and Y_{2t-2}=1 (empty zero list for t=1). Let X=sum_{t>=1} 1[E_t]. Then X_m is EXACTLY the restriction of X to max(1,3-w)<=t<=floor((m-w+2)/2), or zero for w=0. In particular X_m<=X in this coupling. This bypasses any approximation to a random weight-centered window.

For w in [2,3m/4], all t<=floor(m/8) are retained. Thus total variation distance between the finite and limiting distributions is at most Pr(w<=1)+Pr(w>3m/4)+sum_{t>floor(m/8)}2^{-t}, exponentially small. All moments converge by domination. This is a symbolic cycle-to-infinite-word transfer.

## Closed factorial moments

For r>=1, the rth binomial moment is

B_r=E binom(X,r)=sum_{1<=t_1, t_{i+1}>=2t_i}2^{-sum_i t_i}
=2^{2^r-r-1}/prod_{j=1}^r(2^{2^j-1}-1).

Write t_i=2t_{i-1}+u_i, u_i>=0; the weights of t_1,u_2,...,u_r are 2^r-1,2^{r-1}-1,...,1. Geometric summation proves the product. B_0=1. It follows that the probability generating function is the entire function sum B_r(z-1)^r, and Pr(X=k)=sum_{r>=k}(-1)^{r-k} binom(r,k) B_r. Absolute convergence follows from the double-exponential moment decay. In particular mean=1, variance=4/7; density of attained clock values = .732213159782... . Probabilities for k=0,...,4 are .267786840218, .482283461349, .232142859288, .017716537579, .000070300494. Fifth-multiplicity probability ~1.07e-9. The worst-case multiplicity grows doubly logarithmically (Riemann), yet average ambiguity is very small. The limiting tail Pr(X>=r)~B_r: B_r-(r+1)B_{r+1} is a lower bound (indeed for X>=r+1, binom(X,r)-1 <= (r+1)binom(X,r+1)). B_{r+1}/B_r decays double-exponentially; use the latter safe bound.

## Exact finite census, no lag enumeration
For w fixed and r intervals as above with total length L=sum t_i, there are binom(m-L,w-r) binary words satisfying those intervals. Thus the finite unnormalized binomial moments sum this binomial over w=1..m and all admissible doubling chains. Binomial inversion gives exact histogram. Equivalent integer JS replay checked all 136 nontrivial moment slots m=1..16 against direct enumeration, including empty slots. The provided Python replay implements the same exact formula. Additional direct census on N in [0,2^24) gives frequencies 0:.26887667,1:.48356605,2:.23075038,3:.01676625,4:.00004065 (shift of one border versus M convention, convergence unaffected).

## Archive connections (commit summaries are source-pinned starting points, not claims of theorem identity)
- [June gK8 factorial-moment inequality](https://github.com/eliottcassidy2000/math/commit/fcc15675617c8258aa0cc1da06ffae0351d95f2d): raw concentration translated into overlap moments; here the entire moment sequence factors.
- [July nested-gap LRC lacunary branch](https://github.com/eliottcassidy2000/math/commit/3a2da8337fbdbd4f555adc5a2dbf4a5ce5969f90): a growing separation restriction is the structural variable, here ratio 2 and exact independent digit windows.
- [November Pascal-Lyapunov multiplier sign/borrow](https://github.com/eliottcassidy2000/math/commit/26154e9e80c69892dd04fc007680c7b7b0e1e649): restore the physical borrow rather than combine scalar readouts.

Riemann's record law comes from the minimum doubling chain; this law counts ALL chains with weights. Compare Parmenides's rooted-forest crossover: unlike a Poisson bulk plus one coin, the lacunary exclusion here has variance below the mean and an entire generating function with doubly exponentially small factorial moments.
