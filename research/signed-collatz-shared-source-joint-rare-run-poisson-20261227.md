# Independent extreme odd-run Poisson limits on the coupled signed Collatz rails

Let X be Haar-uniform in Z_2 (equivalently, for every n, a common uniform source residue modulo 2^n). Define
    T_+(x)=x/2 for x even, (3x+1)/2 for x odd,
    T_−(x)=x/2 for x even, (3x−1)/2 for x odd.
The two rails use the SAME X. Their finite parity tapes are separately fair by the usual parity-cylinder correspondence ([Lagarias' survey](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf)), but the joint tapes are not independent.

**Theorem.** Let L=L(n) with n 2^(−L) -> lambda in (0,infinity), along any integer sequence on which this limit exists. Let N_+, N_− count odd runs of at least L in the first n flags, counted once by a preceding zero. Then

    (N_+,N_−) => (Poisson(lambda/2),Poisson(lambda/2)),
    independently.

More quantitatively their law is at total variation distance O(log L/L) from independent Poisson laws with means n 2^(−L−1) if n2^(−L) is bounded above and below. The two extreme-run point processes (locations divided by n) likewise converge jointly to independent homogeneous Poisson processes of rates lambda/2. Different thresholds L_+,L_− with n2^(−L_±)->lambda_± in (0,infinity) obey the same theorem with the two respective means. The proof retains the actual shared bit history through the entire argument; no independence or stationarity of the signed seam is assumed. This is a Haar residue theorem, NOT an asymptotic along any one prescribed positive ordinary integer.

## 1. The exact joint seam and the embedded mixed walk

After revealing k low source bits p, on p+2^k u the two current outputs are A u+a and B u+b, where A=3^s,B=3^t and s,t are their past odd counts. Put d=s−t,

    D=B(a+1)−A(b−1),   D_initial=2, A=B=1.

The next source bit is independent fair; the two new flags e,f are separately fair, equal iff D is even. On revealing that bit, direct substitution gives

    2D'=3^(e+f)D+(1−e)3^f B+(1−f)3^e A,
    A'=3^e A, B'=3^f B.

The unknown source bit cancels identically from this seam formula. D stays a strictly positive integer. Write r=v2(D). On equal flags the two possibilities OO and EE are equally likely, with

    OO: D'=9D/2;
    EE: D'=(D+A+B)/2.

Since A,B are odd powers of 3, v2(A+B)=1 when d is even and 2 when d is odd. During an equal phase d is fixed. If d is even, exactly one of EE/OO stays equal at each step. If d is odd and r=1, both leave equality; if r>=2, the next state stays equal, with exactly one branch having r'=1 and the other r'>=2. Consequently the residual equal-phase duration has a uniform exponential tail and mean at most three, regardless of the starting state. In particular the number of mixed instants tends to infinity almost surely. At each mixed instant d changes by an independent fair sign, conditional on its entire past. Between mixed instants d is constant. Thus at the beginning of the successive holding intervals after j mixed increments, d equals an ordinary simple symmetric walk S_j starting at zero, and the conditional mean duration of such a holding interval (including its terminating mixed step) is at most four.

For any integer modulus Q>=2 and a named residue set B_0 modulo Q, this gives the uniform bound

    E #{k<n : d_k mod Q in B_0}
       <= C |B_0| (sqrt(n)+n/Q+1).

Indeed each holding interval has length with conditional mean <=4 and its membership is determined at its start. At most n+1 holding intervals contribute. For the embedded simple walk, the elementary lattice local bound Pr(S_j=x)<=C(j+1)^(-1/2) exp(−c x²/(j+1)) (with parity restriction) gives Pr(S_j mod Q in B_0)<=C |B_0|((j+1)^(-1/2)+1/Q). Sum over j. This proof does not condition on a fixed number of mixed instants, which would in general bias the walk.

## 2. A high-seam return sieve

For L>=3 call a time high when r>=L. While high, the only possible high-to-high transition is OO, which has conditional probability 1/2 and reduces r by one. EE resets r to 0 or 1, since v2(A+B)≤2. Thus high times form clusters of consecutive time instants, with conditional mean cluster length at most two, regardless of the valuation at entry.

The missing ingredient is what happens between clusters. Over h steps with arbitrary fixed paired flags, write a=sum e, b=sum f on that segment. Iterating the exact recurrence yields

    2^h D_end = 3^(a+b) D_start + A_start c + B_start c',

where c,c' are nonnegative integers, each <9^h. To see this, the recursion for c is c_new=3^(e+f)c + 2^j(1−f)3^e 3^(past e count) at step j (and similarly for c'). Bound c_new<=9c+3·6^j; c_0=0 gives c<9^h. Both c,c' vanish exactly for a segment consisting entirely of OO flags.

Suppose two high times lie in DIFFERENT clusters and are separated by 1<=h<=H. At least one of the paired flags is not OO, so not both coefficients are zero. Their combination must be divisible by 2^L because both endpoints are high. If exactly one coefficient is zero, or their nonzero valuations differ, divisibility is impossible whenever 4H<L, since v2 of either nonzero coefficient is <4H. Otherwise strip their common valuation v<4H; the necessary congruence is

    3^d = −(c'/2^v)/(c/2^v) mod 2^(L−v).

The right side is an odd unit. The order of 3 mod 2^m for m>=3 is 2^(m−2) (from v2(3^(2^q)−1)=q+2 for q>=1), so there is at most ONE residue of d modulo that order that solves this, also allowing negative d. Take a common coarser modulus

    Q=2^(L−4H−2), with L−4H>=3.

Every fixed paired word of length h<=H gives at most one class modulo Q. The whole set B_(L,H) of successful classes therefore has size <=sum_(h=1)^H 4^h <4^(H+1). In particular |B_(L,H)|/Q <= 2^(6H+4−L).

**High-occupation lemma.** Let J_(n,L)=#{k<n:v2(D_k)>=L}. Then for any H>=1 with L−4H>=3,

    E J_(n,L) <= C [ 1+n/H +4^(H+1)(sqrt(n)+n/Q+1) ].

List the starts of consecutive high clusters. A cluster whose immediately preceding start is more than H clock steps earlier is charged to a disjoint long gap; at most 1+n/H such starts exist. Otherwise the earlier start must lie in the named residue bank B_(L,H), by the sieve. Each earlier start is charged at most once by its immediately following cluster. Thus the number of close cluster starts is bounded by the all-time occupation of B_(L,H) by d. Apply the holding-walk bound above; then multiply expected number of starts by the uniform conditional expected cluster length <=2 (truncation at n can only reduce it). This proves the lemma.

For L comparable to log_2 n, and specifically (1/3)log_2 n<=L<=2log_2 n, take H=floor(min(L,log_2 n)/12). Then

    E J_(n,L) = O(n/L)

uniformly in that range: 4^H<=n^(1/6), and |B|/Q<=C2^(−L/2). The high seam need not have a limiting stationary law, and the estimate is only an averaged high-valuation bound, not a pointwise tail assertion. This is nevertheless sufficient to control the rare-run interaction.

## 3. Cross-run intersections are negligible

Define a start event E_(i,+) (or E_(i,−)) by flag 0 at time i and then L consecutive 1 flags. The event has conditional probability p_L=2^(−L−1) given all source bits before i. The initial unmarked run can be ignored at cost O(2^−L). Any two non-overlapping windows, on either pair of rails, have exact product probability by conditioning at the start of the later window. Same-rail distinct starts with overlapping windows are impossible.

For cross-rail starts at i and i+d, 0<=d<=L, there is at least one specified flag at every step of the union. The distinct source bits are fair, and forcing at least one flag has conditional probability at most 1/2, so

    Pr(E_(i,+) intersect E_(i+d,−)) <= 2^(−L−d−1).

If d<L, they require both flags odd for r=L−d consecutive steps starting at k=i+d+1. Both-odd steps reduce the valuation of D by one; hence the necessary high seam at k is v2(D_k)>=r. Discard the constraints before k. Over the following L flags the later rail has specified ones, whose conditional probability is exactly 2^−L even given the full shared past. Consequently

    Pr(E_(i,+) intersect E_(i+d,−))
       <= 2^−L Pr(v2(D_(i+d+1))>=L−d).

For d<=L/2, sum over i and apply the high-occupation lemma to get O(n 2^−L /L). Combine this with the first crude bound, sum over d, and include the reflected rail order. The result is

    total expected overlapping cross-run pairs
       <= C n 2^−L [ sum_(0<=d<=L/2) min(1/L,2^−d) + 2^(−L/2) ]
       = O(log L/L)

in the extreme-run window n2^−L≈lambda. This includes simultaneous starts, opposite temporal orientations, and starts whose windows overlap only at a boundary. It is not a claim that finite tapes have product law.

With distinct thresholds L_+,L_− differing by O(1), the same bounds change by absolute constants depending on the threshold difference. The overlap length for a small displacement is at least min(L_+,L_−)−d. All high-seam estimates remain in range.

## 4. A conditional block Poisson argument (no mixing hypothesis)

Partition the n clock steps into consecutive blocks of length floor(sqrt(n)), with a possibly shorter last block. Retain only start windows lying wholly inside one block. The O(n L/sqrt(n)+L) omitted windows have expected total count O(L/sqrt(n)); thus deleting them changes the law by o(1).

For each block B let m_B count its eligible positions (for each rail), and let N_B=(N_(B,+),N_(B,−)). Conditional on all the source bits preceding B, the expectations are exactly (m_B p_L,m_B p_L), because each start is a fixed single-rail pattern and the future bits yield fair conditional flags. Let Y_B be an independent categorical vector with masses m_B p_L at (1,0) and (0,1), and remaining mass at (0,0). Given the past, the total variation distance between the conditional N_B law and that categorical law is bounded by a universal constant times the conditional expected number of pairs of distinct start events in B. Indeed the unconditional count expectation not accounted for by exactly one event is at most E[N_total 1_(N_total>=2)]<=2E binom(N_total,2), and also bounds the possible mass at multiple-event outcomes.

Sum the expected conditional errors. Disjoint-window pairs total O(n sqrt(n) p_L²)=O(1/sqrt(n)); the overlapping-window pairs total O(log L/L) by the previous section (same-rail pairs cannot overlap). So the joint law of block vectors differs by at most O(log L/L) in total variation from the independent categorical vectors. This follows by sequential conditioning (or maximal coupling at each block using the conditional law and the deterministic categorical approximation); conditioning on only previous block vectors can only reduce the expected conditional TV.

Independent categorical blocks can in turn be replaced by a pair of independent Poisson variables of means m_B p_L each at cost O((m_B p_L)²) per block, by expanding the zero and one-event probabilities. Sum, then combine and adjust the lost mean to n p_L. This proves

    d_TV((N_+,N_−), Poisson(n p_L) tensor Poisson(n p_L))
       = O(log L/L).

For disjoint fixed subintervals of [0,1], also cut at their endpoints; the same proof gives independent Poisson counts of rate lambda/2 times interval length in each rail and interval. Tightness of point counts follows from their uniformly bounded means; hence the two rare-run location processes converge jointly. If one records any fixed finite set of excess lengths j>=0, require the next flag after 0 1^(L+j) to be 0: its conditional probability is p_L·2^(−j−1). Overlap control is unchanged by the bounded extra length, and the same categorical argument gives independent geometric excess marks. The joint longest-odd-run threshold law is therefore

    Pr(max_+<L_+, max_−<L_−) -> exp[−(lambda_++lambda_−)/2].

This matches the classical single-tape rare-clump normalization (cf. [Arratia–Goldstein–Gordon, Two Moments Suffice](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf)), but the new ingredient is the signed-seam arithmetic sieve before Poisson approximation.

## 5. Exact finite recurrence replay and archive context

The following exact direct replay checks both physical parity tapes against the seam, the recurrence itself, positivity, and the high-cluster continuation condition on each of the 65,536 source residues through 16 flags (1,048,576 comparisons). It is a finite check of the algebra, not an extrapolation to the Poisson limit.

```js
function v2(x){let r=0;while((x&1n)===0n){x>>=1n;r++}return r}
let checks=0,high=0,cluster=0;const K=16;
for(let x=0;x<1<<K;x++){
 let a=0n,b=0n,A=1n,B=1n,D=2n,U=BigInt(x),P=U,Q=U;
 for(let k=0;k<K;k++){
  let u=U&1n,Y=a+A*u,Z=b+B*u,e=Y&1n,f=Z&1n,ee=P&1n,ff=Q&1n;
  if(e!==ee||f!==ff)throw Error("parity");
  let r=v2(D);if((r>0)!==(e===f))throw Error("equal");
  P=e?(3n*P+1n)/2n:P/2n; Q=f?(3n*Q-1n)/2n:Q/2n;
  let AA=e?3n*A:A,BB=f?3n*B:B,aa=(e?3n*Y+1n:Y)/2n,bb=(f?3n*Z-1n:Z)/2n;
  let DD=BB*(aa+1n)-AA*(bb-1n),
   rhs=(e?3n:1n)*(f?3n:1n)*D+(1n-e)*(f?3n:1n)*B+(1n-f)*(e?3n:1n)*A;
  if(2n*DD!==rhs||DD<=0n)throw Error("seam");
  if(r>=3){high++;if(v2(DD)>=3){cluster++;if(e!==1n||f!==1n)throw Error("high continuation")}}
  A=AA;B=BB;a=aa;b=bb;D=DD;U>>=1n;checks++;
 }
}
console.log({checks,high,cluster});
```

- [Dyadic column seams](https://github.com/eliottcassidy2000/math/commit/89580156076d1ee3333b646108f33fcd2daa8f8d) retain the named shared bit source; the recurrence here exploits its cancellation in the cross-seam.
- [Two-block endpoint residual](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe) is the conceptual bridge from two endpoint conditions to an intermediate literal correction. The modular sieve for short high returns is that correction here.
- [Hierarchical clocks](https://github.com/eliottcassidy2000/math/commit/1d62da1b7ab4d1355c263879d5a31ee4a9da69ee) motivates the embedded mixed walk and the duration ledger rather than an independent-tape assumption.
- [Fixed-count Farey survival](https://github.com/eliottcassidy2000/math/blob/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c/research/collatz_critical_farey_survival_run_poisson_20261225.md) is a different run law conditioned on a ballot carrier. The present theorem uses unconditioned shared Haar sources, not ballistic conditioned histories.

Neither independence of the full parity tapes, a joint Gaussian count limit, positive-integer descent, nor a bound for a chosen exceptional source follows. Ordinary Collatz and Gilbreath remain open.
