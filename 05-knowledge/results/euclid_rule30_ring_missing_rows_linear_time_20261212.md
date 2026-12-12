# Rule 30 ring image loss is linear through early logarithmic time

Let m(w,t) count labeled width-w ring words with no t-step predecessor, and m_w=m(w,1). Set lambda to the root greater than 1 of lambda^3=lambda^2+2. For every fixed t,
`m(w,t)=t*m_w-O_t(rho_t^w)` for some rho_t<lambda. Uniformly for every fixed epsilon>0 and 1≤t≤(1/2−epsilon)log_lambda(w), `m(w,t)/(t*m_w)→1`. Not a statement about a spatial double cover or the infinite seed.

Inputs: [Weil's exact time-two law](https://github.com/eliottcassidy2000/math/commit/11ec1055abe2e993b698be603d46f6f5c3175ad0), [Gauss's unsigned pair transfer](https://github.com/eliottcassidy2000/math/blob/7da8619db8f397136e8d61f7cd1a5887ee896632/05-knowledge/results/gauss_rule30_missing_double_weight_local_law_20261212.md), and [Nemenyi's 010 reset](https://github.com/eliottcassidy2000/math/blob/b29a56c93161c7ef6ae545a28f61469bec4e8b25/05-knowledge/results/nemenyi_rule30_doubled_predecessor_isolated_ones_sync_20261212.md).

## 1. A marker for each forward time

Gauss's unsigned graph has vertices AB, AC, BC. It has AB→AC labeled 0 or 1, AC→AC labeled 0, AC→BC labeled 1, and BC→AB labeled 1. Apart from a possible all-ones word, every orphan (one-step missing word) is read by a closed path in this graph. Its Perron root is lambda, and m_w is asymptotic to lambda^w/2 by Gauss. Reversing the read direction is harmless for the specific blocks below.

Fix j≥1. A cyclic input word containing a block of length at most 2j+C with a lone 0 amidst 1s (j odd), or a pair 00 amidst 1s (j even), can be forced to have 010 in its j-th image by placing the defects away from the ends. On a tape with the indicated finite defect in an infinite ones background, one step produces respectively a single 1 or a run of three 1s, in a zero background. On each subsequent step the rightmost 1 advances one position and the bit immediately to its left toggles: at the former rightmost position the OR equals 1 and the left input is precisely the former next-to-rightmost bit. At time j the next-to-rightmost bit is therefore 0, and the bit just beyond the rightmost one is 0. The entire radius-j dependence cone of that 010 is covered by at most 2j+C initial bits. Extend the runs of ones on both ends by at most two each so that their lengths are divisible by three. The resulting block labels a specific path from AC back to AC, using 111 triangles and either one or two zero loops.

A ring word containing 010 has at most one predecessor: on backward states A,B,C the 0 map has image {A,C}, the intervening 1 sends these to C,B, and the last 0 identifies those. Thus if an orphan's j-th image has at least two predecessors, its closed graph path must avoid the designated path. Denote the count of such orphans by E_j.

## 2. Uniform path avoidance estimate

Let U be the nonnegative adjacency matrix with parallel edges counted. With positive right Perron vector r, put probability r_v/(lambda*r_u) on each labeled edge u→v. U is primitive. There is a constant L0 and from every state a specific length-L0 path ending at AC. Append the designated marker path (length ≤2j+C). Its conditional probability is at least c*lambda^(-2j) from any state, by telescoping r. In successive disjoint blocks of length L0 plus marker length, avoidance is therefore at most (1−c*lambda^(-2j)) raised to the number of blocks. On a closed path of length w the Perron probability is exactly lambda^(-w) per labeled path, so counting for the three starting states gives
`E_j ≤ 1 + 3*lambda^w*(1−c*lambda^(-2j))^floor(w/(2j+C'))`
after adjusting constants. The 1 permits the exceptional all-ones word. For fixed j this is O(rho_j^w) with some rho_j<lambda. Uniformly up to (1/2−epsilon)log_lambda(w), the suppression is exp(−Omega(w^(2epsilon)/log(w))).

## 3. Orphan paths in an arbitrary finite map

Every t-step missing point is within t−1 forward steps of an orphan: take any backward path and stop before depth t at an indegree-zero point. Thus m(w,t)≤t*m_w. Conversely take each orphan's forward path until the first vertex of indegree at least two, excluding that vertex. The prefixes are disjoint, including no repeats within a prefix, because the only predecessors up to the orphan are the marked preceding vertices. Each retained point at distance i<t is indeed missing at time t. The deficit is at most sum over 1≤j<t of (t−j)E_j, by charging the vertices discarded at a first multiple-predecessor hit. The claims follow.

## Exact finite check

Literal succession of images was counted through width 24, times 1–8. Width 24 losses: 159536, 318784, 475212, 629356, 778292, 924112, 1066236, 1206488. Width 23: 94094, 187704, 279267, 368714, 454872, 539374, 621277, 701915. The finite experiment is independent of the entropy-gap proof.
