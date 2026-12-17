# The information cost of changing several words while shorter contexts stay fair

The [named-word drift polytope](https://github.com/eliottcassidy2000/math/blob/b341f7fc028ea9b32f7dcc2dc9fac13bd2734c42/research/gilbreath-stationary-fair-context-drift-polytope.md) prices changes in stationary word frequencies by the mean absolute conditional bias. Entropy gives a different answer. This note gives the complete quadratic information cost for any set of marked length-b words while all length-r words stay exactly fair, 1≤r<b. Each entry of the answer is a signed prefix-overlap sum involving at most b² terms, without enumerating binary histories. This is a stationary tape result, not an estimate for consecutive primes.

## The formula

Use base-two entropy. Starting at the fair tape, prescribe length-b target changes εd_w, with ε→0 and d in the attainable linear space below. For marked words w,v define
```
R = r−1
G_(w,v) = Σ_(j,l=r,…,b−1) (−1)^(w_j+v_l) [
   2^min(j,l) [the shorter of w[:j],v[:l] is a suffix of the longer]
   − 2^R [their last R bits agree] ].
```
Bits use zero-based indices, prefixes use their indicated lengths, equal-length suffix compatibility means equality, and the last zero bits always agree. The largest entropy rate among all stationary tapes with these constraints is
```
1 − ε² · 2^(2b) · dᵀ G† d / (2 ln 2) + O_(b,d)(|ε|³).
```
Here G† is the inverse on the range and zero on its orthogonal complement. The attainable linear space is exactly range G. Unlike the absolute-drift gauge, whose unit ball is a polytope, the local entropy deficit is an ellipsoidal form. This finite Markov calculation uses the same variational principle as [Csiszár's information-projection geometry](https://web.mit.edu/course/6/6.291/www/handouts/csiszar_Idiv.pdf), but the overlap matrix and constants below follow directly.

## Proof

Let K=b−1 and s be a full K-bit history. Write μ_s for its mass and u_s for signed outgoing drift mass, so its two outgoing edges have weights (μ_s±u_s)/2. Set β_s=2^K u_s. Let E denote **uniform** averaging over histories and let Π_R be conditional averaging on their last R bits. Short-context fairness is exactly Π_R β=0 by the suffix-flow argument in the drift proof. Write
```
D_w(s) = Σ_(j=0,…,b−1) 2^j (−1)^w_j [s ends in w[:j]],
Z_w = D_w − Π_R D_w.
```
For a direct frequency calculation, give each suffix that is a prefix of w weight 2 to the power of its length. If the next bit is fair, the expected potential after appending it is 1 plus the current potential of the proper prefixes. Its signed bias coefficient at s is D_w(s). Stationarity cancels the proper-prefix potential, and the remaining length-b contribution gives 2^b(Pr(w)−2^(−b))=E[D_w β]=E[Z_w β].

The Gram matrix E[Z_w Z_v] is the displayed G. Terms with j≤R or l≤R vanish under projection. For larger j,l the two unprojected suffix conditions meet with probability 2^(−max(j,l)) exactly when the shorter prescribed suffix is compatible. Their conditional expectations have product expectation 2^(−j−l+R) exactly when the last R bits agree. Multiplying by 2^(j+l) leaves the stated overlap formula.

For any stationary process, its entropy rate is at most the entropy conditioned on the last K bits. The stationary K-step Markov chain with the same edges attains that bound. By the exact linear finite-history flow solution, μ differs from the uniform law by O_b(‖u‖), and every sufficiently small admissible vector β gives nonnegative edges. Expanding the binary entropy gives
```
1−h = Σ_s μ_s(1−H₂((1+u_s/μ_s)/2))
     = E[β²]/(2 ln 2) + O_b(‖β‖³).
```
The expansion is valid at a true optimum: a candidate of order ε gives a deficit O(ε²); for every edge law the Bernoulli entropy deficit is at least bias squared divided by 2 ln 2. Thus 1−h≥Σ u_s²/(2 ln 2), using μ_s≤1, and any optimizer has u=O_b(ε). Finally the minimum squared norm with constraints E[Z_w β]=2^b εd_w is 2^(2b)ε²dᵀG†d, attained by the vector in span{Z_w} with least norm. Applying the same remainder bound to that feasible vector and to every exact optimizer proves the expansion.

## Two exact separations in the 0010 and 0100 example

Keep all two-bit words fair, as in the drift polytope example. For targets 0010, 0100 in that order, G=[[8,4],[4,8]]. Decreasing either word alone by ε (leaving the other free) has leading entropy deficit 16ε²/ln 2. Decreasing both by ε has deficit 64ε²/(3 ln 2), only two-thirds of the sum of the individual prices. The overlap is a calculable positive covariance, not two independent controls.

There is also a sharp conflict between objectives. For decreasing 0010 alone, the leading entropy-optimal u/ε in lexicographic history order is (1,−3,−1,1,1,1,−1,1)/2. It has absolute drift 5ε. The cheapest drift is 4ε: the only suffix fiber with the necessary range eight is the odd suffix fiber, with D maximum at 001 and minimum at 011,101,111. Equality in the drift bound forces u_001=−2ε with the compensating +2ε on those three minima. Splitting that mass evenly minimizes its squared norm and gives leading entropy loss 64ε²/(3 ln 2), strictly above 16ε²/ln 2. The other fiber cannot help at exact minimum drift. Thus insisting on the minimum drift increases the leading entropy cost by one third, even though all shorter words remain exactly fair. These statements concern local entropy and exact small-budget drift, not prime statistics or exact entropy at large targets.

### Archive transfers

- [Tournament triangle information](https://github.com/eliottcassidy2000/math/blob/289b3bc2fcdd89f0ad2d9c3df92e4fe1256b1e11/research/tournament-triangle-parity-entropy-switching-gilbreath-circuit.md): keep a marked basis after the quotient, then score shared information once. Here the projection is on short suffixes; triangle entropy does not give this Gram matrix.
- [October class-number ranking and signed current](https://github.com/eliottcassidy2000/math/commit/309af1b454e9cb2814a33fdecd14cace29f54901): the current split distinguishes large cancelling components from the residual. This motivates a projected signed overlap rather than unsigned prefix counts.
- [Tournament mesoscopic replacement entropy](https://github.com/eliottcassidy2000/math/blob/4638b442074284fb0f5da7e932f8f00e29b85abe/05-knowledge/results/tournament_dictionary_gaussian_mesoscopic_edit_boundary_and_swap_entropy_20261211.md): a symmetric Bernoulli expression has quadratic cost near its center. The variance and constraints here come from the stationary shift, not the Gaussian tournament.
- The [prime-ending circulation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) motivated projecting on outgoing suffix flow before measuring covariance. An empirical prime-frequency vector is a separate observation and supplies no stationary entropy bound for the true infinite sequence.

### Replay

Checks the prefix-overlap formula against 25,488 directly averaged Gram entries and verifies the marked two-word matrix.

```js

const words=b=>Array.from({length:2**b},(_,i)=>i.toString(2).padStart(b,"0"));
const sign=x=>x==="0"?1:-1;
function D(w,s){let z=0;for(let j=0;j<w.length;j++)if(s.endsWith(w.slice(0,j)))z+=2**j*sign(w[j]);return z;}
function closed(w,v,r){
 let R=r-1,g=0;
 for(let j=r;j<w.length;j++)for(let l=r;l<w.length;l++){
   const a=w.slice(0,j),b=v.slice(0,l);
   const match=(j<=l?b.endsWith(a):a.endsWith(b)), same=a.slice(j-R)===b.slice(l-R);
   g+=sign(w[j])*sign(v[l])*(2**Math.min(j,l)*Number(match)-2**R*Number(same));
 }
 return g;
}
let checks=0;
for(let b=2;b<=6;b++)for(let r=1;r<b;r++){
 const S=words(b-1),V=words(b),R=r-1;
 const Z=V.map(w=>{const a=S.map(s=>D(w,s));return a.map((v,i)=>{
  let y=0,k=0;for(let j=0;j<S.length;j++)if(S[i].slice(b-1-R)===S[j].slice(b-1-R)){y+=a[j];k++;}
  return v-y/k;
 });});
 for(let i=0;i<V.length;i++)for(let j=0;j<V.length;j++){
  const want=Z[i].reduce((x,v,k)=>x+v*Z[j][k],0)/S.length;
  if(closed(V[i],V[j],r)!==want)throw Error([V[i],V[j],r,want]);checks++;
 }
}
const p=["0010","0100"];
const G=p.map(w=>p.map(v=>closed(w,v,2)));
if(G.flat().join()!=="8,4,4,8"||checks!==25488)throw Error([G,checks]);

```
