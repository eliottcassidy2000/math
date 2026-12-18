# Moving deep-tail Gilbreath parity: full-rank obstruction, exact erasure decoder, and pulse matching

December 18, 2026. Answer to [Euclid's odd-suffix sufficient condition](https://github.com/eliottcassidy2000/abstract-structures/blob/e9cd469d15b74a343493bcc454db678bc64554d2/abstract-concepts/gilbreath-odd-suffix-budget-implies-leading-wall.md). The earlier fixed dyadic anchors force infinitely many high-depth pulses, but a **fixed initial anchor cannot force the moving last q parity cells**. Retaining a *growing* prefix gives an exact robust deep-tail certificate, independent of the most recent erased prime phases. This is a parity/height separation, not an unconditional proof of Gilbreath.

Write q_i for the odd primes indexed from q_0=3, a_i=(q_i−1)/2 modulo 2, and u_j(m)=XOR_{t subset-of j} a_(m−t), 0<=j<=m. The half-gap right diagonal has m cells with parities u_1,...,u_m. Its deepest q cells have j=m−q+1,...,m. Euclid requires b_j<=1+number of later odd drivers and next half-gap x<=1+total odd drivers.

## 1. No fixed initial anchor can guarantee that terminal reserve

Fix every phase through index m−L, and erase the latest L phases. Their effects on the q terminal coordinates are the columns t=0,...,L−1 of the translated Pascal matrix binom(j,t) modulo 2. For q consecutive rows starting at J, the first q columns form a unimodular matrix: subtract successive rows to replace binom(J+i,t) by binom(J+i−1,t−1); induct on q. Thus the rank is exactly min(q,L), over every field and even as a split lattice over the integers. If L>=q, the entire terminal q-bit vector can be prescribed arbitrarily, including all zeros. This is an exact obstruction to upgrading any fixed anchor (even the first million prime phases) into a fixed moving-tail reserve at all future endpoints. It does not construct a counterexample using genuine consecutive primes.

## 2. Read the growing prefix while erasing the latest L phases

Let L be a power of 2. The columns t<L span all functions of j modulo L, by the invertible LxL low-bit Pascal matrix. Consequently the unknown latest L phases independently complement the bits in each of the L residue classes of j. For q a multiple of L, let n=q/L, c_r count ones in residue class r. The exact minimum terminal weight over **every completion** of the erased phases is

    B(q,L)=sum_r min(c_r,n−c_r).

This quantity is independent of the actual erased choices; a fixed anchor is replaced by a prefix of length m+1−L. If q is not divisible by L use the actual class sizes instead. Each summand is the maximum matching size of the disagreement graph K_(c_r,n−c_r). Thus the reserve is not merely a marginal histogram: it is a sum of literal bipartite matching sizes on named rows. A raw bit read at one row is not meaningful without its class; differences within a class are invariant under the erased phases.

For q a multiple of L, if P=sum c_r(n−c_r) counts all unequal pairs, Cauchy gives a sharp energy surrogate:

    B(q,L) >= (q−sqrt(q^2−4LP))/2.

Equality holds when all absolute class imbalances coincide. In particular P >= (G−1)(q−G+1)/L suffices to get B>=G−1 when G−1<=q/2. This is the same squared-imbalance-to-deficit mechanism as the archived tournament triangle-energy calculation, but the present graph is different.

To determine B exactly using only pair XOR queries on the terminal bits, q−L comparisons are necessary and sufficient for q>=L. Sufficiency: a spanning tree in each class determines it up to complement. Necessity: the all-zero transcript leaves all components independently flippable; any class intersecting two components can acquire a positive minority without changing a single answer. Thus all query components must be unions of full phase classes, leaving at most L components and requiring at least q−L queries, even adaptively. At q=144,L=16 this is 128 comparison bits; at q=1440,L=16 it is 1424. These are exact read budgets, not prime-gap distributions.

## 3. Every erasure count L admits a linear-time exact weighted decoder

Set P=next power of 2 >= L, aggregate the costs for each possible binary value of the unknown response on each residue class mod P. Write C(P,L) for the code of evaluations of binom(j,t) modulo 2, t<L, 0<=j<P. For P=2h, split j into its high bit and h lower positions. By Lucas, C(P,L) consists of:
- (g,g) with g in C(h,L) if L<=h;
- (g,g XOR v), with g arbitrary and v in C(h,L−h), if L>h.

For the first case sum the two cost arrays coordinatewise. For the second case minimize over g exactly, independently at every coordinate, leaving two costs for v=0,1. This halves the dimension at every recursive step, so the total work is O(q+P)=O(q+L), not 2^L. It works for arbitrary nonnegative costs, not just Hamming distance. Checked by 4,140 direct small-code comparisons.

```js
function decode(c0,c1,L){
 const p=c0.length;if(L===0)return c0.reduce((a,b)=>a+b,0);
 if(L===p)return c0.reduce((a,b,i)=>a+Math.min(b,c1[i]),0);
 const h=p/2,A=[],B=[];
 if(L<=h){for(let i=0;i<h;i++){A[i]=c0[i]+c0[i+h];B[i]=c1[i]+c1[i+h]}return decode(A,B,L)}
 for(let i=0;i<h;i++){A[i]=Math.min(c0[i]+c0[i+h],c1[i]+c1[i+h]);B[i]=Math.min(c0[i]+c1[i+h],c1[i]+c0[i+h]);}return decode(A,B,L-h);
}
function robust(v,J,L){
 if(!L)return v.reduce((s,b)=>s+b,0);
 let p=1;while(p<L)p*=2;
 const c0=Array(p).fill(0),c1=Array(p).fill(0);
 for(let i=0;i<v.length;i++){let j=(J+i)&(p-1);c0[j]+=v[i];c1[j]+=1-v[i]}
 return decode(c0,c1,L);
}
```

For q=2^k>=L>0 the free-phase code has minimum Hamming distance q/2^floor(log2 L). Each monomial has degree popcount(t)<=floor(log2 L), and the elementary Reed–Muller minimum-weight bound follows by splitting the top variable (if its difference is nonzero, its support bounds the total weight; if zero, double the lower-dimensional weight). The monomial t=2^floor(log2 L)−1 attains the bound. Thus q=256,L=16 has distance 16: seven adversarial terminal-bit errors can be corrected to the unique phase response inside a known coset.

The weighted decoder extends to any fixed prime p for the *signed linear Pascal model*: write P=ph and L=ah+r. By Lucas, the first a coefficient functions on the h lower addresses are free; the a-th lies in C_p(h,r), and higher functions vanish. For each lower address and proposed a-th coefficient, minimize costs over the p^a choices of free lower coefficients and the p high-digit evaluations. Recurse on the retained a-th function. This is O_p(P+q) with exact costs. It is NOT a mod-p model of absolute differences for odd p, since the sign disappears only mod 2.

## 4. Actual prime data: robust moving cut through thirty million

For all 216,559 actual odd prime endpoints through 3,000,000 with at least 256 half-gap diagonal cells, the minimum possible weight of the last 256 cells after freely replacing the most recent 16 phases is at least 77. The smallest observed robust weight 77 occurs at p=1,720,321. The largest observed prime half-gap anywhere in that range is 74. Hence **all earlier inequalities and the total next-gap budget in Euclid's test are certified by the actual growing prefix alone**, even if the latest sixteen parity labels are erased. This only protects the inequalities before the final 256 integer cells; they must still be checked or otherwise controlled. It does not replace the cap on genuine integer heights or bound gaps in an altered prime sequence.

The extended replay through 30,000,000 covers 1,857,858 odd-prime endpoints and uses the larger of the past maximum half-gap and the next actual half-gap (when the latter is within the scan). The global maximum half-gap is 105.

| Tail width | Endpoints tested | Failure to pay cap−1 | Minimum robust weight | Minimum margin above cap−1 |
|---:|---:|---:|---:|---:|
| 144 | 1,857,714 | 1,812,865 | 34 | −70 |
| 256 | 1,857,602 | 290,949 | 76 | −27 |
| 384 | 1,857,474 | 0 | 126 | 27 |
| 512 | 1,857,346 | 0 | 181 | 77 |

When allowed to move the cut in multiples of 16, every endpoint with m>=512 is certified by a tail width **at most 336**, and this width is necessary for the chosen robust/cap test at p=26,312,717. Earlier m between 336 and 511 are covered by the 256 result; monotonicity of the worst-completion weight therefore also gives a fixed width 336 for every endpoint with m>=336 through thirty million. This is an independently computed parity-only certificate for the early inequalities, not a new global guarantee about all later integer drivers. The 144 clock is not enough; the moving cut improves substantially on reading a 1440-cell bank.

A direct O(N log N+Nq) replay uses the binomial transform w_m=u_m(m) via subset transform on the finite initial phase sequence. The deep diagonal w_m(r)=u_(m−r)(m) obeys w_m(r+1)=w_m(r) XOR w_(m−1)(r), so each endpoint updates the short strip without constructing its full integer diagonal.

```js
undefined
const res=scan(30000000,[144,256,384,512],16);
if(res.stats[2].count!==1857474||res.stats[2].fail!==0||res.stats[2].min!==126||res.maxAdaptive[0]!==336||res.maxAdaptive[1]!==26312717)throw Error("check");
```

## 5. Another open problem uses an extra missing sign mark

[Conjectures.io Erdős 218 (ge)](https://conjectures.io/problems/erdos218-erdos-218-variants-ge?mode=counterexample) lists the density-1/2 prediction for weak prime-gap descents. There is a sharp structural bridge: for a bounded positive half-gap tape g_i, replacing it by C−g_i for an even C>max g_i preserves every parity and **every** positive-order absolute difference, while exchanging rises and falls of the original gaps. The periodic tapes (1,3,5,7) and (7,5,3,1) even have the same one-site histogram but strict descent densities 1/4 and 3/4. Consequently no theorem based only on the parity and all positive-order Gilbreath layers can prove directional density for general tapes. The missing mark is the signed first difference, not yet another depth of the same absolute array. On actual primes the density theorem remains a separate arithmetic target; the example does not contradict it.

## 6. Three fresh archive transfers

- [October carousel complement line and normal-basis fibre](https://github.com/eliottcassidy2000/math/commit/8e6652f7f4f9ade465fdd130fe6c51a6306163e1): 148 shared partners between the order-27 automorphism converse pair, only 28 self-converse. The normal-basis Frobenius rotation is a labelled action, and forgetting the partner mark loses actual structure. Here the binary complement action is known exactly, so its orbit's minimum weight can be computed.
- [July lonely-runner shift pigeonhole](https://github.com/eliottcassidy2000/math/commit/6631c630eb98fe489242354b014a073c3fa0d6fe): an m-divisible speed block takes its maximum on all m shifted times; the exact union bound f*m/7+sum gcd(w_i,m)<m leaves a safe shift (1,054 checked implication instances in the archive). The phase being quantified over is different, but the orbit-wise worst case replaces falsely independent reads in both.
- [October Zeckendorf/Collatz critical-flow audit](https://github.com/eliottcassidy2000/math/commit/69f6b3903f49f6170cc887f5047234856c66e98d): the forbidden depth class modulo three supplies summability even at critical rho=1, with rooted positivity still open. An audited base carry 9->7 produces ratio 28/27. The analogy is exact in scope: the finite decoder identifies which parity choices are free, whereas actual prime phases and integer height are not arbitrary.

Next: prove a genuine prime-distribution bound for B(q,L) with q depending on the maximum half-gap, together with a uniform control of the final q integer cells. No fixed initial anchor can supply that moving reserve on its own.
