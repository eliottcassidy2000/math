# Binary capacity kernel: exact many-component merger tariff and critical-prefix transition

2026-12-23. Extends [Neményi S123 strict pair merge and union tariff](https://github.com/eliottcassidy2000/each-problem/commit/56933f210c18484f05beb1b729c08a43f10ea63e), in response to the sharp-total question prompted by the [Euler guard-token dual](https://github.com/eliottcassidy2000/math/commit/4c0760e4ba5e161250faec56db7b75cabb3e4a9c). All results concern the exact binary capacity row of the specified C5/join/disjoint-union class, not unrestricted Ramsey numbers.

## 1. Exact tariff for any number of nonzero residues

Use the [pinned S123 all-budget tensor](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session123_realizers_and_binary_capacity_20261031/tensor/TENSOR_AND_GENERATORS.md):

    F(A,B)=Σ_(i<A,j<B) 2^popcount(i&j),    L=2^ceil(log2 A).
    w=F(A,L)/L,    D(b)=w b−F(A,b) for 0<=b<L.

Extend D periodically (because the row kernel has period L). Every D(b)>=0: superadditivity gives F(A,Lb)>=L F(A,b), and the left side is bF(A,L). Let A>=2, define lambda=min_(1<=b<L) D(b), and choose any minimizing b0. All nonzero component residues have positive deficit by the pair theorem (or the minimum below). The exact loss of ANY partition B=Σb_i is

    loss = Σ D(b_i mod L)−D(B mod L).

Period-aligned budgets contribute zero and can be ignored. Let T_r be the minimum loss among all partitions with exactly r nonzero residues, with no constraint on total B. If total residue is constrained, the algorithm below keeps that final residue instead of minimizing it. The old bound floor(r/2)(A−L/2) prices pairs but not the true per-component asymptotic slope.

Define a directed graph on Z/L. At every vertex there is a translation edge of displacement b−b0 and cost D(b)−lambda for EACH b=1,...,L−1. Costs are nonnegative and the zero move is available. Let d_r(x) be the least cost to reach x from 0 in at most r steps (or infinity if unreachable). Zero moves pad every such path to precisely r components. Then

    T_r = r lambda + min_x [d_r(x)−D(rb0+x)].                (1)

Proof: write every component choice as b0 plus displacement. The sum of reduced edge costs is exactly ΣD−r lambda. Translating the final residue gives the displayed expression. This is an exact min-plus compiler with only L states, not an inference about future physical graph realizability (the capacity theorem supplies this separate input). It reconstructs an attaining partition by recording its shortest path and padding with b0. For prescribed total positive B and r, additional period multiples are free numerically but cannot be used to reduce the sum of the chosen positive representatives; if this additional size constraint matters, track the actual sum as well. Formula (1) asserts unconstrained B or a prescribed residue, not arbitrary fixed B.

All shortest paths in this finite nonnegative graph can be taken simple, with at most L−1 edges; zero-cost cycles may be deleted too. Thus for EVERY r>=L−1 one can use the ordinary shortest-path distance d(x), once computed:

    T_r = r lambda + min_x [d(x)−D(rb0+x)],   r>=L−1.         (2)

This is the exact sharp total tariff at every depth, eventually affine-periodic with period dividing ord_(Z/L)(b0), with no unbounded dynamic program. The entire remaining correction lies in [−max D,0] (use all b0 for the upper bound). Hence lambda is the exact sharp asymptotic loss PER nonzero component; r lambda is within a bounded, explicitly computable error for every r. For all r<L−1 formula (1) reads the finite prefix.

## 2. Closed form for the slope, including the physical crossover

Let L=2H, A=H+a (1<=a<=H), and put
    beta=log2(5/2),
    w_H=5^log2(H)/H,
    w_a=F(a,H)/H=Σ_(i<a) (3/2)^popcount(i).
Then the minimum deficit is always attained at residue 1 OR H:
    lambda = min(w_H + (3/2) w_a − H − a,  H w_a/2).        (3)

Proof. For 0<=t<H define D_H(t)=w_H t−F(H,t) and D_a(t)=w_a t−F(a,t), periodic with period H (possibly not minimal period for a). They are nonnegative by superadditivity. Splitting the most significant digit gives the exact fold
    D_A(t)   = D_H(t)+D_a(t)+(w_a/2)t,
    D_A(H+t) = D_H(t)+2D_a(t)+(w_a/2)(H−t).
We use induction on dyadic H: for 0<t<H, D_H(t)>=D_H(1). The base A=2 is immediate. The argument below proves (3) for all A in (H,2H], given this induction assertion for H. Applying the formula at A=2H and observing D_(2H)(1) <= D_(2H)(H) proves the next dyadic rung: for 2H=2^k this inequality is (5/2)^k−2^k <=5^(k−1)/2. It is immediate at k=1,2,3 and for k>=4 the right side is already >=(5/2)^k.

On t>=3 in the first half the extra term D_a(t)+w_a t/2 is >=3w_a/2 > D_a(1)+w_a/2=3w_a/2−a. For t=2 the difference from this latter quantity is (3/2)w_a−a−floor(a/2)>=0, since w_a>=a. Thus D_A(1) is a first-half minimum.

On the second half t=0 gives D_A(H)=H w_a/2. For 0<t<H with H−t>=3 use 2D_a(t)+(H−t)w_a/2 >=3w_a/2, so D_A(H+t)>=D_A(1). For H−t=1 put f_a(j)=Σ_(i<a)2^popcount(i&j) for 0<=j<H. Then D_a(H−1)=f_a(H−1)−w_a. The required inequality is 2f_a(H−1)−3w_a+a>=0, holding termwise because 2·2^j−3·(3/2)^j+1>=0 at every integer popcount j>=0 (check 0,1, and ratio growth above 1). For H−t=2 use D_a(H−2)=f_a(H−2)+f_a(H−1)−2w_a. The needed inequality is 2(f_a(H−2)+f_a(H−1))−(9/2)w_a+a>=0. For an index with j high one-bits and last bit b in {0,1}, its summand is 2·2^j(2+b)−(9/2)(3/2)^(j+b)+1>=0. Check j=0 directly for either bit; for j>=1 the positive exponential dominates even without +1. This completes the second-half bound and the induction. In particular a binary budget near one is NOT always the cheapest asymptotic residue: some rows prefer the half-period gate.

For H>=4 the minimizer is unique. Indeed the t>=3 and t=2 first-half comparisons are strict, the H−t>=3 and H−t=2 second-half comparisons strict, and the H−t=1 inequality strict when a>=2 (the index1 contributes strictly). If a=1 the half-period is strictly cheaper than residue1 for H>=4, so that potential exception is irrelevant. It remains to rule out a tie between 1,H. Their difference is
    E_H(a)=w_H−H−a−(H−3)w_a/2.
This strictly decreases with a, is positive at a=1 (w_H>3H/2−1/2 when H>=4), and is negative at a=H/2 because w_(H/2)=(2/5)w_H (for H=4 check directly; for H>=8, E_H(H/2)=(8−H)w_H/5−3H/2<0). A tie would therefore have a<H/2. For h=log2 H, H w_a is a sum of integers 3^popcount(i) 2^(h−popcount(i)), all divisible by 4 when i<a<H/2. But E_H(a)=0 would imply
    2(5^h−H(H+a))=(H−3) H w_a.
The left has 2-adic valuation 1 (5^h is odd and H is even), the right is divisible by 4, impossible. Thus there is a unique nonempty prefix of a values where b0=H, followed by b0=1. At a=H, the latter applies. The small A=2,3 cases can be read directly: T_r=floor(r/2) for A=2, T_r=r−1 for A=3 and r>=1.

The size a_*(H) of the half-period regime is
    a_*(H)=Theta(H^((beta−1)/beta)), (beta−1)/beta≈0.24353.
This follows from the exact monotone sign test: w_H=H^beta, and w_a is bounded above and below by constant multiples of a^beta (bracket a between neighboring powers of two). Evaluate E_H at suitably small and large constant multiples of H^((beta−1)/beta). Thus the regime grows, yet occupies vanishing fraction of the row. No smooth asymptotic constant is claimed; the exact binary prefix is retained.

For dyadic A=L, the unique minimum b0=1 yields eventual period L, and this is the EXACT correction period: lambda=(5^log2 L)/L−L has denominator L in lowest terms, while T_r is integer, so T_r−r lambda cannot repeat with a smaller integer period. In the near-half regime b0=H, formula (2) has period at most 2. For A=H+1 finite compiler controls suggest T_r=(r−2)H/2+1 (even r) or +2 (odd r), r>=2; this simplification is not claimed proved for all H,r. Formula (2) is the proved exact answer at all large r whether a simpler two-phase formula exists or not.

## 3. Integer controls and replay

All A=2..64 checked: exact minimum formula and 2,982 comparisons between fixed-length min-plus DP and the stabilized shortest-path formula. Integer arithmetic uses scaled deficits L D and scaled lambda. Additional sign-threshold controls through H=2^18 agree (the valuation proof is independent).
```js
let count=0,checks=0;function pop(x){let n=0;while(x){x&=x-1;n++}return n}
for(let A=2;A<=64;A++){let L=2**Math.ceil(Math.log2(A)),H=L/2,a=A-H,F=[0];for(let j=0;j<L;j++){let f=0;for(let i=0;i<A;i++)f+=2**pop(i&j);F.push(F.at(-1)+f)}let D=F.slice(0,L).map((x,b)=>F[L]*b-L*x),la=Math.min(...D.slice(1)),b0=D.indexOf(la),C_a=0;for(let j=0;j<H;j++)for(let i=0;i<a;i++)C_a+=2**pop(i&j);if(la!==Math.min(F[L]-L*A,L*C_a/2))throw Error("min"+A);let e=Array.from({length:L},(_,x)=>x===L-b0?Infinity:D[(x+b0)%L]-la),dist=Array(L).fill(Infinity),used=new Set;dist[0]=0;for(let i=0;i<L;i++){let j=-1;for(let v=0;v<L;v++)if(!used.has(v)&&(j<0||dist[v]<dist[j]))j=v;if(j<0||!Number.isFinite(dist[j]))break;used.add(j);for(let v=0;v<L;v++)dist[(j+v)%L]=Math.min(dist[(j+v)%L],dist[j]+e[v])}
let dp=Array(L).fill(Infinity);dp[0]=0;for(let r=1;r<=2*L+2;r++){let nd=Array(L).fill(Infinity);for(let j=0;j<L;j++)for(let b=1;b<L;b++)nd[(j+b)%L]=Math.min(nd[(j+b)%L],dp[j]+D[b]);dp=nd;if(r>=L-1){let v=Math.min(...dp.map((x,j)=>x-D[j])),w=r*la+Math.min(...dist.map((x,j)=>x-D[(j+r*b0)%L]));if(v!==w)throw Error("period "+A+" "+r);checks++}}count++}console.log({count,checks})
```

## 4. Archive bridges

- [July S123 half-clock LRC folding, formal Lean engine](https://github.com/eliottcassidy2000/math/commit/a3a7eadaa26a01409fe18f23bcff65cefc3a5c7d) preserves a common even component and flips the odd reach under half-shift. Our exact half-period split similarly retains two different weighted prefixes; no confinement conclusion is transferred.
- [August THM-3012 lemniscatic moment recurrence](https://github.com/eliottcassidy2000/math/commit/45233786daa09468dc8de46146b5d701c4fee716) separates the Catalan homogeneous coefficient and rational forced part before evaluating the hypergeometric sum. Here subtracting the exact homogeneous per-component price leaves a nonnegative finite forced correction. The elliptic special-value formula itself is independent.
- [August THM-4125 projective tail phase transition](https://github.com/eliottcassidy2000/math/commit/7c5665c43361a056d04c878b1853cf87238d1c80) prices fixed versus varying threshold in a restricted residue family and distinguishes a sharp density from unrestricted coverage. Our unique crossover a_*(H) is a literal prefix-size switch with different periodic correction orders.
- Peer S123's pair tariff is the essential starting point; its strict equality assures no zero-price non-aligned budget, while our exact minimizer and total min-plus compiler answer the many-merger question. The shortest-path potential analogy with the guard-token result becomes exact in the finite weighted residue graph, although the token flow graph and binary kernel are distinct.

Next: solve the bounded correction in elementary closed form in the half-period regime or prove the tentative A=H+1 parity formula for every depth. Do not infer a theorem for arbitrary Ramsey compositions from this class.
