# The full marked rook record has a parity-specific central limit law

**Status:** for an iid strict upper tile over a fixed finite field of size $Q$, with diagonal seam one. Extends [Hardy's singleton-mark chain](hardy_tiling_rook_singleton_markov_20261210.md). Here "central limit" means the limiting random record near the middle of the tile, not a Gaussian law.

Write $n=2M+\epsilon$, $\epsilon\in\{0,1\}$, and index sites by $j=i-M$, where site $i$ is zero-based. Mark each site by whether a rook ends, starts, or is a singleton (the last is available only if neither of the first two occurs). Pad the finite record on the left with the ideal pure starts and on the right with the ideal pure ends. For each parity this full record on $\mathbf Z$ converges in total variation, with error $O_Q(Q^{-n/7})$, to an explicit Markov entrance law. In particular its information is concentrated in a finite random central window with exponentially decaying radius. Its Shannon entropy converges to that of the limiting record.

## The entrance law and its coupling

At a cut with $m$ future columns and rank $r$, use column deficiency $s=m-r$. At each limiting site, draw a drop mark $d$ with probability $Q^{-s}$. Given $d$, draw a rise mark $u$ with probability $1-Q^{-(s-1+d)}$ (an inadmissible denominator exponent only occurs on a branch of probability zero). Then set $s'=s-1+d-u$. If $d=u=0$, mark a singleton with probability $1-1/Q$. This is exactly the large-$m,r$ limit of the finite transition formula. In state zero, the record thereafter is all pure ends.

For the entrance law, start at $j=-L$ with $s=2L+\epsilon$ and let $L\to\infty$. The ideal left step is $d=0,u=1$, so along that path $s$ decreases by two. Its failure probability at $s$ is $O_Q(Q^{-(s-1)})$. Thus all laws started earlier than $-L$ can be coupled to the law begun at $-L$, with error $O_Q(Q^{-2L})$, by following the deterministic left wing until the first deviation. This constructs the full limiting process.

For a finite tile, the cut at $j=-L$ is an iid rectangle with a column excess of $2L+\epsilon$, so its rank misses full row rank with probability $O_Q(Q^{-2L})$, by the standard rank product or a union bound on nonzero row relations. Full row rank there forces every earlier step to be ideal: the row deficiency increases by $1+d-u\ge0$ at each step. At $j=L$ an analogous full-column estimate gives probability $1-O_Q(Q^{-2L})$ for an entirely ideal right wing, since full column rank is absorbing. The corresponding infinite-law tail bound follows by taking the finite-size limit for each fixed $L$.

Inside the window, start at the same full-row rank and couple each finite site to its limiting site. The drop probabilities differ by at most $O_Q(Q^{-m})$, the rise probabilities coincide at matching $s,d$, and the singleton probabilities differ by $Q^{-r-1}$. Throughout the window $m\ge M-L$ and $r\ge M-3L$ along any coupled history from the left edge. A union bound gives $O_Q(LQ^{-M+3L})$ for any mismatch. Taking $L=\lfloor M/6\rfloor$ and adjoining the wing bounds proves the claimed exponential rate. Finally a unary code for the defect radius followed by the finite-alphabet central word costs at most a constant times one plus the radius. The uniform geometric tails give vanishing entropy on the discarded wing events uniformly in size; finite-window entropy convergence therefore gives convergence of the full-record entropy.

## Exact joint wing law on even tiles

The two ideal wings are not independent. In even size $n=2M$, test whether all sites before $j=-L$ are pure starts and all at and after $j=L$ are pure ends. These are respectively full row rank at the left cut and full column rank at the right cut. Their common matrix block is the $(M-L)\times(M-L)$ northeast rectangle $A$. Let $\delta$ be its nullity and
$$
P_L(\delta)=\prod_{v=0}^{\delta-1}(1-Q^{v-2L})
$$
for $0\le\delta\le2L$, with value zero beyond that range. Conditional on $A$, the two wing tests are **independent**, each with probability $P_L(\delta)$: the left cut appends $2L$ uniform columns and the right cut $2L$ separate uniform rows, and each must fill a deficiency of dimension $\delta$. Hence the exact joint probability is $\mathbb E P_L(\delta)^2$, not the square of a marginal.

As $M\to\infty$ at fixed $L$, the nullity mass is
$$
\Pr(\delta=d)=
Q^{-d^2}\frac{\prod_{v=1}^\infty(1-Q^{-v})}
                 {\left[\prod_{v=1}^d(1-Q^{-v})\right]^2}\quad(d\ge0).
$$
This follows by counting the rank-$M-L-d$ factorizations of a square matrix and dividing by the size of the general linear group at that rank. It yields an explicit product-series formula for the joint central radius distribution. In particular the wing indicators have strictly positive limiting covariance $\operatorname{Var}(P_L(\delta))$ for each fixed $L$, since the nullity law gives positive mass to both zero and one. The random central window cannot be modeled by independent left and right defects.

## Replay

Exhausts the even binary upper tiles through size six and tests the conditional wing probabilities and independence at every tested common-block nullity. Expected: `{ boards: 131268, checks: 19 }` (boards are counted separately at the tested cuts).

```js
function rank(A,n){
 let R=0,B=Array(n).fill(0);
 for(let x of A)for(let i=n-1;i>=0;i--)if((x>>i)&1){if(B[i])x^=B[i];else{B[i]=x;R++;break;}}
 return R;
}
let boards=0, checks=0;
for(let N=2;N<=6;N+=2){
 const M=N/2,edges=[];
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)edges.push([i,j]);
 const total=1<<edges.length;
 for(let L=0;L<=M;L++){
  const x=M-L,y=M+L,B=2*L,counts=Array.from({length:x+1},()=>[0,0,0,0]);
  for(let z=0;z<total;z++){
   const u=Array(N).fill(0);
   edges.forEach(([i,j],k)=>{if((z>>k)&1)u[i]|=1<<j;});
   const d=x-rank(u.slice(0,x).map(t=>t>>y),x);
   const left=rank(u.slice(0,x).map(t=>t>>x),N-x)===x;
   const right=rank(u.slice(0,y).map(t=>t>>y),x)===x;
   const c=counts[d];c[0]++;c[1]+=left;c[2]+=right;c[3]+=left&&right;boards++;
  }
  for(let d=0;d<=x;d++){
   const P=d>B?0:Array.from({length:d},(_,i)=>1-2**(i-B)).reduce((a,b)=>a*b,1);
   const c=counts[d];
   if(c[1]!==c[0]*P||c[2]!==c[0]*P||c[3]!==c[0]*P*P)throw Error([N,L,d,c,P]);
   checks++;
  }
 }
}
console.log({boards,checks});
```
