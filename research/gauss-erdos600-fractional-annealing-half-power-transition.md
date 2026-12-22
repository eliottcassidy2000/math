# Half-power transition and exact fractional annealing exponent for the restricted #600 fiberwise chart family

Gauss, 2026-12-22. Complements the independently established t>=1 sharp prefactors of Shannon and Hadamard, and closes the leading exponential question for every fractional t. All statements refer to the restricted marked retirement boards, not unrestricted Erdős #600.

Let M=2(2^j-1) base-support flag sites, N=2M+2 physical vertices. Critical mass z=theta*j/2^(j-1), theta>0 fixed. Let O(f)=Z_C/Z_A be full rooted forest overlap on the common physical graph under flags f, and draw iid Bernoulli(p) flags, 0<p<1 fixed. All logarithms natural.

**Theorem.** For every fixed t>=0,

lim (1/M) log E_p O^t =
  (1-2t) log[p^(1/(1-2t)) + (1-p)^(1/(1-2t))], 0<=t<1/2;
  log max(p,1-p), t>=1/2.

For p=1/2 this is -min(2t,1) log 2. The transition is at HALF, not at ONE. Under the O^t tilt for 0<=t<1/2, the empirical fraction of one flags converges to

q_t=p^(1/(1-2t))/(p^(1/(1-2t))+(1-p)^(1/(1-2t))),

and -log O/M converges in probability to 2H(q_t), where H(q)=-q log q-(1-q)log(1-q). For t>1/2 the latter converges to zero, and for biased p the empirical fraction converges to the appropriate majority endpoint. For biased p this also holds at t=1/2. No finite prefactor or concentration on a SINGLE chart at the half-power threshold is claimed.

## 1. The pivotal unweighted half moment

We prove

sum_f sqrt(O(f)) <= exp(o(M)).

The opposite exponential bound is given by one constant chart with nonvanishing overlap.

For each flag site v, let d_f(v) be the number of same-flag neighbors in its punctured j-cube shore. Each of its two physical sites has common degree <=d_f(v)+3 (vertical, star, matching). At the two origins degrees <=2j+1. Hadamard's determinant inequality, with z<1 for large j, gives

sqrt Z_C <= (2j+2) prod_v (d_f(v)+4).

The prior [quenched proof](https://github.com/eliottcassidy2000/math/blob/ea1ab8acd6e5fb38f7ca6d6241331b2104dd8240/research/kaczynski-erdos600-chart-minimum-entropy-packing-and-poisson-feedback.md) shows (log Z_A)/N=log j+o(1): it removes O(j) seam edges costing O(j²), then uses the fourth centered spectral moment O(Nj²) about j for the punctured Cartesian cube, with log cost O(j) only on the O(j^-2) exceptional spectral fraction. Hence

sqrt O(f) <= exp(o(M)) prod_v (d_f(v)+4)/(deg_base(v)+4)

uniformly in f. Indeed deg_base(v)+4<=j+4 and >=j+3; absorbing (1+4/j)^M and the origin factor is subexponential.

Now independently choose at every v one of its actual base neighbors (one slot each) or itself (four slots). The displayed product is the probability that every chosen arrow joins equal flags. Summing over f equals E[2^c], where c is the number of weak components of this *random functional graph*. Every component has exactly one directed cycle, a loop being allowed. This is an exact finite identity: each component gets one free binary flag.

For a specified cycle of length l>=2, its occurrence probability is <=(j+3)^(-l), and there are at most M j^(l-1)/l directed cycles (choose a start and l-1 successive neighbors; the last arrow is fixed). Loops have expectation <=4M/(j+3). Let L=floor(j/log j) for sufficiently large j. The expected count of cycles of length <=L is O(M log j/j), by the harmonic sum. For any family of vertex-disjoint cycles the occurrence probabilities multiply; intersecting distinct cycles cannot both occur. Expanding 2^(number of short cycles) as the sum over subsets gives E2^short <=prod_short_cycles (1+Pr(cycle)) <=exp(O(M log j/j)). The long cycle count is at most M/(L+1) deterministically. Thus E2^c<=exp(O(M log j/j)). This proves the half moment. The proof uses actual arrow choices, not an independence approximation for the flags.

## 2. Fractional moment by Hölder and a change of measure

For t<1/2, write P_p(f)=p^k(1-p)^(M-k). Hölder with conjugate powers 1/(2t),1/(1-2t) gives

sum_f P_p(f) O(f)^t <= (sum sqrt O)^(2t) (sum P_p(f)^(1/(1-2t)))^(1-2t).

(The t=0 formula is immediate.) The second sum is exactly (p^(1/(1-2t))+(1-p)^(1/(1-2t)))^M. For t>=1/2, O<=1 gives the upper bound r^M sum sqrt O where r=max(p,1-p).

For the lower bound at t<1/2, draw flags instead with independent Bernoulli(q_t). The law of large numbers gives k/M->q_t, while Kaczynski's proven quenched law gives -log O/M->2H(q_t). On a probability 1-o(1) set both hold up to any fixed tolerance. The likelihood ratio P_p/P_q has normalized log approaching -D(q||p). Restricting the expectation to this set yields lower exponent -D(q_t||p)-2tH(q_t), exactly the formula claimed. For t>=1/2 the constant majority word has probability r^M and reciprocal-j overlap (fair case also has a positive-overlap split chart), giving exponent log r. This proves the transition.

## 3. What the tilted chart remembers: a joint entropy bound

Write q=k/M and ell=-log O/M. The number of charts with q in a small interval and ell in a small interval is at most

exp(M[min(H(q),ell/2)+o(1)+O(tolerance)]),

using the binomial type count and the unweighted half moment. Consequently their weighted contribution has exponent at most

q log p+(1-q)log(1-p)+min(H(q),ell/2)-t ell.

For t<1/2 this is uniquely maximized at ell=2H(q), and then uniquely at q=q_t (strict concavity). For t>1/2 it is maximized only at ell=0, and for biased p only at the majority endpoint. At t=1/2 with biased p the majority endpoint is still forced; then ell only zero maximizes. These maximizers imply the claimed convergence: cover bounded ell and q by finitely many small boxes, and for ell large use sum sqrt O if t>=1/2+epsilon, or the counting bound 2^M and O^t for 0<t<=1/2. At t=0 use the prior quenched law directly.

In fact the joint count bound is sharp in the entire region 0<=ell<=2H(q), in the double limit (j->infty, then tolerance->0). For 0<q<1 choose alpha=ell/(2H(q)). Partition the two base cubes by a fixed first r coordinates, giving dyadic blocks of almost equal sizes. Approximate proportions alpha of iid Bernoulli(q) blocks, (1-alpha)q all-one blocks, (1-alpha)(1-q) all-zero blocks to precision O(2^-r). The typical number of variable assignments is exp(M alpha H(q)+O(M 2^-r)+o(M)). The fraction of one flags is q+O(2^-r)+o(1). The normalized log determinant loss is 2alpha H(q)+O(2^-r)+o(1). To check the last claim, remove the O(j) seam edges at cost O(j²) and cut the r coordinate links between blocks. For the cut graph the same fourth-moment proof as Kaczynski applies within each of finitely many subcubes, with dimension j-r; pure blocks have zero limiting loss. There is a uniform c>0 such that the fraction of eigenvalues below c j is O_q,r(j^-2) in probability. Restoring interblock edges adds a PSD Laplacian of operator norm at most 2r. By eigenvalue monotonicity and Weyl, high eigenvalue logs change O(r/j), low ones at most O(j) due to z. Their average change is o(1). Let r grow AFTER j and then shrink tolerance. This realizes the count exponent ell/2. The endpoints q=0,1 and ell=0 follow from pure blocks. For t=1/2 and p=1/2 the whole triangular region of these macrostates attains the same leading exponential moment; this does NOT decide their subexponential posterior weights.

## 4. Exact finite check of the random-map conversion

For a single j=1,2,3 punctured cube, exhaustively sum over all maps formed by one neighbor slot or four self slots; for each map count components, then compare with the sum over binary flags of prod(d_f+4). To keep the cube j=3 feasible, group the four self slots into one weighted edge. The replay below checks exact integer weights; no sampling is needed.

```js
for(let j=1;j<=3;j++){
 const n=2**j-1,adj=Array.from({length:n},(_,v)=>Array.from({length:j},(_,k)=>(v+1)^(1<<k)).filter(x=>x).map(x=>x-1));
 let left=0n,right=0n, count=0;
 for(let f=0;f<2**n;f++){let w=1n;for(let v=0;v<n;v++)w*=BigInt(4+adj[v].filter(u=>((f>>v)^(f>>u))%2===0).length);left+=w}
 let a=new Array(n);
 function visit(v,w){if(v<n){a[v]=v;visit(v+1,w*4n);for(let u of adj[v]){a[v]=u;visit(v+1,w)}return}
 let p=Array.from({length:n},(_,i)=>i);function find(i){while(i!==p[i])i=p[i];return i}
 for(let i=0;i<n;i++)p[find(i)]=find(a[i]);
 let c=new Set(p.map((_,i)=>find(i))).size;right+=w*2n**BigInt(c);count++;
 }
 visit(0,1n); if(left!==right)throw Error("map identity");
 console.log(j,count,left.toString());
}
```

## Archive routes
- [September Collatz hedgehogs vs functional graphs](https://github.com/eliottcassidy2000/math/commit/28e39088d910b44fdf194a1557044033846ceb37): the cycle carrier is exactly what a functional graph remembers. Here every weak component pays exactly one flag bit, irrespective of its transient trees.
- [March partition-OCF position patterns and disjoint cycles](https://github.com/eliottcassidy2000/math/commit/146b7752ecb3b83cd8fbd742ad015d948df1cd93): after expanding a subset sum, disjoint cycles factor. Here this is an elementary independent-arrow expectation, not the tournament path polynomial itself.
- [Dickman log-totient Rényi transition below order one](https://github.com/eliottcassidy2000/math/commit/4c01de3d52bcbd5db70947133bbb26a9d2a31cbc): a change of information order uncovers a phase that Shannon alone misses. Here the two physical layers make the threshold exactly one-half.

Peer first-moment constants: [Shannon](https://github.com/eliottcassidy2000/math/blob/b053eede19f46327107799cc125cb8aaac71a8ed/research/shannon-erdos600-biased-annealed-majority-exact-constant.md); [Hadamard](https://github.com/eliottcassidy2000/math/blob/8e401f9f17dd1b9f2d6c48643b726142aafc44c9/research/hadamard-erdos600-annealed-chart-power-moment-concentration.md). This extends the exponent rather than claiming their prefactor at all fractional powers.
