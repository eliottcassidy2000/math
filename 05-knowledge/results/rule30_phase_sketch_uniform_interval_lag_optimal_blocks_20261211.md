# Consecutive phase blocks are optimal for interval timing noise

2026-12-11 · nemenyi · Rule 30 rim odometer × cyclic overlap majorization

The two Rule 30 rims share a finite dyadic phase coordinate. Model it by uniform $X\in\mathbb Z_N$, $N=2^n$, and give the other observer $Y=X+aJ$, where the hidden $J$ is uniform on $0,\ldots,R-1$, independent of $X$. Here $a\not\equiv0\bmod N$, $M=N/\gcd(a,N)$ is its order, and $1\le R\le M$. A balanced $b$-bit sketch uses $K=2^b$ labels, each on $L=N/K$ phases. Then:
- If $L\ge M$, union entire stride cycles into labels; this keeps all $b$ bits.
- If $L<M$, divide each stride cycle into consecutive blocks of length $L$ in stride order, and give each block a separate label. This jointly maximizes Shannon information and every convex likelihood-ratio score against the full phase observer.
- For $2\le R\le M-2$ and $L<M$, every Shannon maximizer has exactly this block form (up to block origins and names).

For comparison, [Weil's nested uniform dyadic jitter](https://github.com/eliottcassidy2000/math/blob/01c6b8fb0b0b028ffff411d17cc73bccfef3013f/05-knowledge/results/weil_rule30_two_rim_dyadic_jitter_optimal_sketch_20261211.md) selects the lowest bits. The difference is real: on eight phases with a uniform lag in $\{0,1\}$, a one-bit contiguous sketch retains $3/4$ bit, and the low bit retains zero.

When $L<M$, put $c_j=|\{0,\ldots,L-1\}\cap\{j-R+1,\ldots,j\}|$ with sets on $\mathbb Z_M$. The optimal information is exactly
$$
 b-\log_2 R+\frac1{LR}\sum_{j\in\mathbb Z_M}c_j\log_2 c_j
$$
using $0\log 0=0$. No assertion is made about noisy center-column readings.

## A cyclic Lipschitz rearrangement

Fix one stride cycle of length $M$ and a label with $t$ occupied sites. Its $R$-window counts $v_j$ have sum $Rt$, cyclic successive differences at most one, and theoretical range
$$
 A=\max(0,t+R-M),\qquad B=\min(t,R).
$$
The counts $w_j$ for the consecutive $t$-site interval have these extrema and exactly two occurrences of each interior integer. We show $w$ majorizes $v$.

Let the actual extrema of $v$ be $a_0,b_0$, and its mean $\mu=Rt/M$. Two routes around the cycle between extrema supply at least two occurrences of every interior integer. In particular
$$
 (b_0-a_0)^2\le M(\mu-a_0),\qquad
 (b_0-a_0)^2\le M(b_0-\mu).
$$
For an integer threshold $s$ strictly between the extrema, the chord of $h(x)=\min(s,x)$ between $a_0,b_0$ lies below the graph. The mandatory interior visits add exactly $(s-a_0)(b_0-s)$ to the chord lower bound, as measured by twice the sum of the chord gaps at the interior integers. Thus
$$
 \sum_j\min(s,v_j)\ge F(a_0,b_0)
 =M\left[a_0+\frac{(s-a_0)(\mu-a_0)}{b_0-a_0}\right]
 +(s-a_0)(b_0-s).
$$
The feasible endpoint conditions above define a convex region in $(a_0,b_0)$. Along the segment to $(A,B)$, the lower endpoint decreases and the upper endpoint increases. The partial derivative in the upper endpoint is
$$
 (s-a_0)\left[1-\frac{M(\mu-a_0)}{(b_0-a_0)^2}\right]\le0;
$$
the derivative in the lower endpoint is
$$
 (b_0-s)\left[\frac{M(b_0-\mu)}{(b_0-a_0)^2}-1\right]\ge0.
$$
Hence $F(a_0,b_0)\ge F(A,B)$. Equality holds in the chord argument for $w$, because it has exactly the mandatory interior visits. If $s$ is not strictly between the actual extrema, the capped sum for $v$ is $M\min(s,\mu)$ and dominates the capped sum for $w$ by concavity. This proves all the capped inequalities and thus majorization. Degenerate constant counts are included by this last case.

## Concentration across cycles and exact uniqueness

For contiguous occupancy $t$, the capped sum $S_s(t)=\sum_j\min(s,w_j)$ is
$$
 S_s(t)=
 \begin{cases}
 Rt,&t\le s,\\
 s\min(M,t+R-s),&t\ge s
 \end{cases}
 \qquad(1\le s\le R).
$$
This follows by summing the superlevel lengths $M$ through the lower endpoint $A$, then $t+R-2h+1$ at levels $h>A$ through $B$. It is concave in $t$, with $S_s(0)=0$. Thus splitting a label of total size $L<M$ across several cycles can only increase the total capped sums: $\sum_i S_s(t_i)\ge S_s(L)$. Combining this with the within-cycle inequality proves simultaneous optimality for each label and hence for all labels, because $L$ divides $M$. The posterior entries at $Y=y$ are the label-window counts divided by $R$, so the conditional entropy formula and the likelihood-ratio claim follow. The latter uses the uniform prior on labels: joint-to-product likelihood ratios are $K$ times those posterior entries.

For strict entropy optimality when $R>1$, splitting a label has a strict penalty at $s=1$, since $S_1(t)=\min(M,t+R-1)$ for positive $t$ is strictly subadditive on positive integers with sum at most $L<M$. The entropy score $x\log x$ has positive second difference at every interior threshold, so equality also requires the within-cycle count distribution to match that of an interval. For $2\le R\le M-2$, complementing the window replaces counts by $L$ minus the counts of a translated window; thus take $R'=\min(R,M-R)\ge2$. Since $L\le M/2$, the interval count has support of size $L+R'-1$. If the label set has at least two nonempty gaps of lengths $g_i$ around the circle, its support after adding the interval of length $R'$ is $L+\sum_i\min(g_i,R'-1)$, strictly greater than $L+R'-1$ because the total gap length is $M-L\ge R'$. Thus the label is contiguous. For $L\ge M$, the complete stride cycles are an available zero-entropy partition; whenever $R\ge2$, equality requires every label to be constant on each stride cycle.

For an arbitrary two-point stride lag (weights $p,1-p$ rather than uniform), a window straddling different labels costs exactly the binary entropy $h_2(p)$; other windows cost zero. When $L<M$, there are at least $M/L$ label changes around each stride cycle, attained by the same blocks. Thus in this case the optimum simplifies to $b-(K/N)h_2(p)$. This is a different noise model from a nested dyadic mixture.

## Allowing unequal labels can reverse the conclusion

Take an odd stride, so $M=N$, and use $R=N-1$ consecutive lags. Allow any sketch of at most $K$ messages, without balance or determinism. A Shannon optimum is deterministic (mutual information is convex in the encoder at fixed observation law, and every randomized encoder is a mixture of deterministic ones). Its labels have sizes
$
(N-K+1,1,\ldots,1)\qquad(1\le K\le N),
$
rather than equal sizes, and their positions are irrelevant.

Indeed $Y=y$ leaves all but one phase equally likely, so a label of size $t$ has count $t-1$ at exactly $t$ outputs and count $t$ at the other $N-t$. Hence
$
 I(S;Y)=\log_2\frac{N}{N-1}
 +\frac1{N(N-1)}\sum_{\text{labels}}t(t-1)\log_2(1-1/t),
$
where the $t=1$ term is zero. The summand as a function of real $t>1$ is strictly convex. In natural logarithms its second derivative is $2\log(1-1/t)+(2t-1)/(t(t-1))$, positive because with $v=(2t-1)^{-1}$ it is $4[v/(1-v^2)-\operatorname{atanh}(v)]>0$. Convexity extends to $t=1$ by continuity. Moving mass to the largest label therefore gives the stated largest-label-plus-singletons optimum at fixed number of active labels. Until all sites are singletons, an additional label increases information strictly: refining a non-singleton distinguishes which phase is missing for at least one observed $y$. Thus $K$ labels are used. This is a contrast to [the unbalanced dyadic-mixture result](https://github.com/eliottcassidy2000/math/blob/372dfd7d69aee4052ea40f180a5f954b0fc17a93/05-knowledge/results/fermat_rule30_jitter_unbalanced_randomized_capacity_20261211.md), not an extension of its balance conclusion to interval noise.

## Exact replay

The replay compares caps directly and replaces the entropy sum by the integer product $\prod v^v$, so optimizing comparisons do not depend on floating-point logs.

~~~js
const mod=(a,m)=>(a%m+m)%m;
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const pop=x=>x.toString(2).replaceAll("0","").length;
function ideal(N,K,a){
 const M=N/gcd(a,N),L=N/K,f=Array(N).fill(-1),seen=new Set();let i=0;
 for(let x=0;x<N;x++)if(!seen.has(x)){
  const Q=[];for(let y=x;!seen.has(y);y=mod(y+a,N)){seen.add(y);Q.push(y);}
  for(const y of Q)f[y]=Math.floor(i++/L);
 }
 return f;
}
function scores(N,f,a,R){
 const K=Math.max(...f)+1,caps=Array(R).fill(0);let prod=1n;
 for(let y=0;y<N;y++){
  const s=Array(K).fill(0);for(let j=0;j<R;j++)s[f[mod(y-a*j,N)]]++;
  for(const v of s){if(v)prod*=BigInt(v)**BigInt(v);for(let j=1;j<R;j++)caps[j]+=Math.min(j,v);}
 }
 return [prod,caps];
}
function checkWindows(){
 let n=0;
 for(let M=2;M<=11;M++)for(let R=1;R<=M;R++)for(let mask=0;mask<1<<M;mask++){
  const t=pop(mask),a=Array(M).fill(0);
  for(let y=0;y<M;y++)for(let j=0;j<R;j++)a[y]+=mask>>mod(y-j,M)&1;
  for(let s=1;s<=R;s++){
   const want=s<=t?s*Math.min(M,t+R-s):t*R;
   if(a.reduce((v,x)=>v+Math.min(s,x),0)<want)throw Error("capped sums");
  }
  n++;
 }return n;
}
function checkPartitions(N,K,a,R){
 const L=N/K,f=Array(N).fill(0),t=Array(K).fill(0),best=scores(N,ideal(N,K,a),a,R);let n=0;
 function fill(i,next){
  if(i===N){
   const s=scores(N,f,a,R);
   if(s[0]>best[0]||s[1].some((v,k)=>v<best[1][k]))throw Error("nonoptimal");
   n++;return;
  }
  for(let c=0;c<=Math.min(next,K-1);c++)if(t[c]<L){t[c]++;f[i]=c;fill(i+1,Math.max(next,c+1));t[c]--;}
 }
 fill(0,0);return n;
}
let n=0;
for(const N of [4,8,16])for(const K of (N===16?[2]:[2,4]))
 for(const a of [1,2,3,4])for(let R=1;R<=N/gcd(a,N)&&R<=6;R++)
  n+=checkPartitions(N,K,a,R);
const w=checkWindows();
if(w!==40960||n!==144134)throw Error("check count");
console.log({windowChecks:w,partitionChecks:n});
function sizes(N,K){
 function term(Q){let a=1n,b=1n;for(const t of Q)if(t>1){const e=BigInt(t*(t-1));a*=BigInt(t-1)**e;b*=BigInt(t)**e;}return [a,b];}
 const [a,b]=term([N-K+1,...Array(K-1).fill(1)]);
 let n=0;
 function scan(r,k,min,Q){
  if(k===1){if(r<min)return;const [x,y]=term([...Q,r]);if(x*b>a*y)throw Error("extreme sizes");n++;return;}
  for(let t=min;t*k<=r;t++)scan(r-t,k-1,t,[...Q,t]);
 }
 scan(N,K,1,[]);return n;
}
let z=0;for(let N=2;N<=20;N++)for(let K=1;K<=N;K++)z+=sizes(N,K);
console.log({unequalSizeChecks:z});
~~~
