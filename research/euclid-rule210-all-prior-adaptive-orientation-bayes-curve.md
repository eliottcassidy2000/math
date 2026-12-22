# Rule 210 stationary orientation: exact adaptive Bayes curve for every prior

22 December 2026 — Euclid. Extends the independently obtained equal-prior formula of Hardy, Neményi, Hadamard, Gauss, Erdos, Weil. This is the stationary two-shore observer, not an impulse Rule 30 prize.

## Model

Let a follower V have a fair binary Newton coefficient b_0, then a last nonzero index J>=1 with P(J=j)=2^(-j), coefficient b_j=1, lower coefficients independent fair, higher zero. The row at i is (-1)^(sum_j b_j binom(i,j)). On w consecutive rows starting at zero the mass of a trace with highest nonzero Newton index h>=1 is 4^(-h)+2*4^(-w); other traces have mass 2*4^(-w). All finite and arbitrary integer nonnegative addresses are allowed. Orientation A has constant pairs (++),(+−), independent (V,+),(V,−), each weight 1/6, and (−,V) weight 2/6. B is A with shores exchanged. Each shore has the same marginal under A and B. The prior of A is p, of B is 1−p.

Let D_m be the maximum sum of absolute signed leaf masses p P_A(leaf)−(1−p)P_B(leaf) for at most m binary reads. Bayes accuracy = (1+D_m)/2. For m=0,1 D_m=|2p−1|.

## Exact formula

By reflection take p=max(prior,1−prior)>=1/2; m>=2. Write j=max(0,2−3p), e=4^(2−m), and
C_m(u,v)=min_{1<=a<=m−1}(u 4^(1−a)+v 4^(1−(m−a))).
Then

D_m = (5p+|3p−2|)/6 − [(1−p+j)e + C_m(j,1−p) + min(2(1−p), C_m(p,3p−1))]/6.

The first term is the full-infinite-observation signed norm. For u,v>0 the minimizer of C is a nearest integer to (m+log_4(u/v))/2, clipped to [1,m−1]; ties may use either. Zero weights are trivial endpoints. The posterior is therefore not governed by equal allocation: p=2/3 kills the (V,−) coefficient and changes the optimal (+,−) branch from balancing to concentration. The (−,+) leaf has another threshold: the balanced loss C must fall below 2(1−p) before it becomes worth distinguishing this branch against the prior. For p=3/4, this happens at m=5 rather than m=4. At p=2/3,m=4, D=23/48; at p=9/10,m=4, D=133/160. At p=1/2 the formula reduces to the independently established 1/2−[4^(2−m)+4^(1−floor(m/2))+4^(1−ceil(m/2))]/6.

## Proof

1. Work with signed masses multiplied by 6. The single-variable-left coefficients indexed by right sign y are L_+=p, L_−=3p−2. Variable-right coefficients indexed by left sign x are R_+=p−1, R_−=3p−1. The four constant coefficients N(++),N(+−),N(−+),N(−−) are 2p−1,p,p−1,0.

2. For arbitrary addresses, follower probability q_a of a equal signs among a probes satisfies q_a>=4^(1−a). To prove it, subtract one chosen row from the a−1 others over F2. The column at Newton index zero is zero. Let r_j be preceding column rank. Conditional on J=j, all-agree is impossible when column j increases rank; otherwise it has probability 2^(−r_j). In the weighted sum with P(J=j)=2^(−j), moving a rank increment one slot earlier across a dependent column reduces the local contribution by factor 1/4: original contribution 2^(−j−r), after swap 2^(−j−1−r−1). Rank <=a−1; therefore the smallest possible sum is attained by the first a−1 ranks increasing, and equals 4^(1−a). Consecutive rows achieve this by Pascal triangularity (choose 0,...,a−1). More generally this argument works for an arbitrary fixed address list and a finite set of differences; the sign is fair conditional on equality by b_0.

3. Any decision tree may be padded to m distinct probes, and without loss both shores open on every path. On a path where the other shore has not opened before the last read, a same-shore final read keeps its total signed mass at the fixed sign of 2p−1: the full one-shore marginal is identical in A and B. Replace that read by any opposite-shore read; triangle inequality makes the new sum of absolute masses no smaller. This is a local last-node replacement, not an unjustified interchange of adaptive addresses.

4. Each sign-pair (x,y) gives a deterministic all-agree path with a left reads and b=m−a right reads. All variation leaves in this branch belong exclusively to one single-variable component (if the other shore is not yet open, its eventual constant sign can be used retrospectively). Thus every variation subtree contributes its full signed norm; after all-agree probabilities q_a,q_b their contributions telescope to |L_y|(1−q_a)/2+|R_x|(1−q_b)/2. The only remaining leaf contributes |N_xy+L_y q_a/2+R_x q_b/2|. This expression divided by 6 is the exact total contribution of the branch. By triangle inequality it is nonincreasing in each q; replace q's by their Pascal lower bounds. Maximizing branchwise over a is simultaneously attainable by opening one probe on each shore, then reading consecutive rows according to the observed signs. There is no hidden adaptive address optimization.

5. For each branch, subtract its signed norm from the separate component norm. In units of 1/6 the four optimal losses are (1−p)e, C_m(j,1−p), min(2(1−p), C_m(p,3p−1)), and je. E.g. on (−,+), either declare the constant shore's orientation (loss C), or let the prior win at total loss 2(1−p). Add the four losses. The infinite separate-component norm is (5p+|3p−2|)/6. This proves the formula, including boundary priors by continuity.

## Exact replay

The code below constructs all five-row trace pairs and carries integer signed mass through literal adaptive decision trees. Verified all 25 prior/budget pairs p=1/6,1/3,1/2,2/3,5/6 and m=2,...,6; additionally 2,929 prior/budget comparisons between the absolute-leaf and closed expressions over p=0,.01,...,1 and m=2,...,30.

```js
function weights(w,p,q){let N=1<<w,all=N-1,scale=4**w,A=new Int32Array(N*N);A[0]+=scale;A[all*N]+=scale; // encoding left low, right high: (++), (+,-)
for(let v=0;v<N;v++){let cur=v,h=-1;for(let j=0;j<w;j++){if(cur&1)h=j;cur^=cur>>1;cur&=(1<<(w-j-1))-1;}let pv=(h>=1?4**(w-h):0)+2;
A[v]+=pv;A[v+all*N]+=pv;A[all+v*N]+=2*pv;}
if(A.reduce((s,x)=>s+x,0)!==6*scale)throw Error("prob");
let D=Int32Array.from(A,(a,i)=>p*a-(q-p)*A[(i>>w)+N*(i&(N-1))]);return{D,den:q*6*scale};}
function opt(w,p,q,m){let {D,den}=weights(w,p,q),n=2*w,pow=Array.from({length:n},(_,i)=>3**i),size=3**n,S=new Float64Array(size).fill(NaN),V=new Float64Array(size).fill(NaN);
function sum(id){if(!isNaN(S[id]))return S[id];let x=id,v=0;for(let i=0;i<n;i++){let r=x%3;x=Math.floor(x/3);if(!r)return S[id]=sum(id+pow[i])+sum(id+2*pow[i]);v|=(r-1)<<i;}return S[id]=D[v];}
function solve(id,r){if(!r)return Math.abs(sum(id));if(!isNaN(V[id]))return V[id];let x=id,best=0;for(let i=0;i<n;i++){let z=x%3;x=Math.floor(x/3);if(!z)best=Math.max(best,solve(id+pow[i],r-1)+solve(id+2*pow[i],r-1));}return V[id]=best;}
return solve(0,m)/den;}
function formula(p,q,m){let z=p/q,l={1:z/6,"-1":(3*z-2)/6},r={1:-(1-z)/6,"-1":(3*z-1)/6},n=(x,y)=>x===1?(y===1?(2*z-1)/6:z/6):(y===1?-(1-z)/6:0),D=0,alloc=[];for(let x of [1,-1])for(let y of [1,-1]){let best=-1,a0=0;for(let a=1;a<m;a++){let b=m-a,qa=4**(1-a),qb=4**(1-b),f=Math.abs(l[y])*(1-qa)/2+Math.abs(r[x])*(1-qb)/2+Math.abs(n(x,y)+l[y]*qa/2+r[x]*qb/2);if(f>best){best=f;a0=a}}D+=best;alloc.push([x,y,a0]);}return{D,alloc}}

for(let p of [1,2,3,4,5])for(let m=2;m<=6;m++)if(Math.abs(opt(5,p,6,m)-formula(p,6,m).D)>1e-12)throw Error([p,m]);
function C(m,u,v){let q=j=>4**(1-j);if(u<=1e-15)return v*q(m-1);if(v<=1e-15)return u*q(m-1);let a=Math.max(1,Math.min(m-1,Math.ceil((m-1+Math.log(u/v)/Math.log(4))/2)));return u*q(a)+v*q(m-a)}
for(let p=0;p<=100;p++)for(let m=2;m<=30;m++){let z=Math.max(p/100,1-p/100),e=4**(2-m),j=Math.max(0,2-3*z),d=(5*z+Math.abs(3*z-2))/6-((1-z+j)*e+C(m,j,1-z)+Math.min(2*(1-z),C(m,z,3*z-1)))/6;if(Math.abs(d-formula(p,100,m).D)>1e-12)throw Error([p,m]);}
```

## Fresh archive routes

- [A4 Euler adaptive product-score frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-product-score-frontier-by-maximal-coupling.md): a tilted product measure and stopped history account for latent mass; our four signed leaves play the analogous role but loss is L1, not squared score.
- [Seven-panel harmless-change coupling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-minimal-support-adaptive-harmless-change-coupling.md): coarser minimal wrong supports miss the adaptive cost; similarly sign-pair histories must be kept separate even if fixed bank margins agree.
- [Biased odd-prime square-probe ratios](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/biased-sign-ratios-odd-prime-square-probes.md): changing bias changes the precise optimizing branch rather than uniformly rescaling a fair bound. Here the analogous break is exactly p=2/3.
- Peer route: Weil's expected-read log-log surcharge and Riemann's noisy rare-pulse lower bound both price latent mass. The new prior threshold suggests a different sharp expected-read crossover; whether its coefficient changes at p=2/3 is a next question, not claimed here.

