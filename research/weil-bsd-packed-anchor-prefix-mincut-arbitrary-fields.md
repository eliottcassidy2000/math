# Packed anchor cuts with positive interval coefficients reduce to exact min-cut

[Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/ee128a898fadaa0f80711d7a0f7bcf8d6fd66942/abstract-concepts/bsd-packed-anchor-cut-interactions-and-tail-certificate.md) identified a weighted MaxCut with fields on named binary pack choices, not reducible to min-cut by merely flipping some spins. [Neményi](https://github.com/eliottcassidy2000/math/blob/baff7e2688e392eb01f4b5d25800217ef3d87d94/research/nemenyi-bsd-equal-charge-irregular-packed-cut-alternation.md) proved positive interval coefficients for arbitrary ordered equal-charge blocks and found the zero-field ground states. Keeping extra prefix variables gives a different lift: an exact min-cut for *arbitrary fields*, with no symmetry of spacings or shapes. It also computes the exact best nonalternating competitor.

## Prefix lift

For spins σ_i=±1 define y_0=0 and y_i=number of plus spins in positions 1 through i. Thus y_i−y_(i−1)∈{0,1}. With θ_lr≥0 the field-dependent objective, up to a constant, is

    (1/2) Σ_(l<r) θ_lr [2(y_r−y_(l−1))−(r−l+1)]²
      + Σ_i h_i [2(y_i−y_(i−1))−1].

The field is linear in these labels. For one interval put u=l−1,v=r,L=v−u and θ=θ_lr. Its only mixed term after expansion is −4θ y_u y_v. Take threshold bits z_(i,a)=1[y_i≥a] for 1≤a≤n, with z_(0,a)=0. The identities y_i=Σ_a z_(i,a) and y_i²=Σ_a(2a−1)z_(i,a) turn all single-label terms into unary costs. Each mixed term of the form −4θ z_(u,a)z_(v,b) equals a directed cut cost 4θ z_(u,a)(1−z_(v,b)) plus the unary −4θ z_(u,a). No negative arc capacity is needed. Either sign of unary coefficient is represented by one terminal arc plus a constant.

The hard implications z_(i,a)⇒z_(i,a−1), z_(i−1,a)⇒z_(i,a), and z_(i,a)⇒z_(i−1,a−1), where the first and last have a≥2, impose a threshold list and exactly the step constraint. The graph has O(n²) vertices and O(n⁴) arcs by direct construction. Hard capacities can be replaced by one plus the sum of all finite capacities; a feasible labeling always exists. A cut reconstructs its spin word uniquely after reading the threshold labels.

A word is nonalternating iff some adjacent increments are both zero or both one. Either fixed increment is encoded by tightening one of the monotone threshold constraints to agreement or to a one-level shift. Taking the best of these 2(n−1) forced-cut answers gives the optimum over all nonalternating words; subtract the cheaper alternating score to get the exact margin, even when negative. This is not a min-cut on the original signed graph. It adds ordered cumulative labels and then uses a submodular quadratic in their differences.

If the input heights are logarithms of positive rationals, the comparisons can be done exactly: all constructed capacities and all residual capacities in an augmenting-path algorithm stay in the additive group of logarithms of positive rationals. Addition and subtraction become product and quotient, and order comparison becomes comparison of rationals. A hard-capacity increment may use log 2 in place of 1. The claim here is about the finite graph construction and arithmetic operations, not a bit-complexity bound for an arbitrary real oracle. Negative interval coefficients, e.g. from unequal-charge layouts, need not be representable by this network.

## Archive tests and scope

The [shift-graph cut](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/05-knowledge/results/gauss_erdos592_shift_graph_exact_maxcut_odd_inversion_defect_20261212.md) uses a named binary state and retains actual cut edges; here the added prefix state explains why the original sign obstruction does not transfer. [Square-sum radial cuts](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/square_sum_radial_cut_gram_and_alternating_strips_20261214.md) also separate positive squares from reference choices. [Collatz rotating cuts](https://github.com/eliottcassidy2000/math/blob/becc8414b15242f925eb2408535ca6cd300a97b4/research/weil-collatz-coincidence-seams-exact-descent-through-level-17.md) motivate storing cumulative occupancy instead of merging intervals that merely have equal counts. This does not show that the Chapter 15.5 mixed-family comparison has positive interval coefficients, or identify its reduced embedding.

## Replay

576 exact finite controls compare max-flow with brute force, including both kinds of forced adjacent increments. The integer score in the replay is twice the objective above (without its constant).

```js
function cut(n,terms,H,fixed={}){
 const N=n*n+2,s=0,t=N-1,I=(i,k)=>1+(i-1)*n+k-1,cap=new Map(),C=new Float64Array(N);
 const hard=[];
 function edge(i,j,w){if(i===j||!w)return;const k=i*N+j;cap.set(k,(cap.get(k)||0)+w)}
 for(const [u,v,w] of terms){
  const L=v-u;
  for(let a=1;a<=n;a++){
   C[I(v,a)]+=4*w*(2*a-1-L);
   if(u)C[I(u,a)]+=4*w*(2*a-1+L)-8*w*n;
  }
  if(u)for(let a=1;a<=n;a++)for(let b=1;b<=n;b++)edge(I(u,a),I(v,b),8*w);
 }
 for(let i=1;i<=n;i++)for(let a=1;a<=n;a++){
  C[I(i,a)]+=4*(H[i-1]-(H[i]||0));
  if(a>=2)hard.push([I(i,a),I(i,a-1)]);
  if(i>1)hard.push([I(i-1,a),I(i,a)]);
  if(a>=2)hard.push([I(i,a),i>1?I(i-1,a-1):t]);
  if(fixed[i]===0)hard.push([I(i,a),i>1?I(i-1,a):t]);
  if(fixed[i]===1){
   if(a===1)hard.push([s,I(i,a)]);
   if(i>1)hard.push([I(i-1,a),a<n?I(i,a+1):t]);
  }
 }
 for(let i=1;i<t;i++)if(C[i]>=0)edge(i,t,C[i]);else edge(s,i,-C[i]);
 let inf=1+[...cap.values()].reduce((a,b)=>a+b,0);
 for(const [i,j] of hard)edge(i,j,inf);
 const A=Array.from({length:N},()=>new Map());
 for(const [k,v] of cap){const i=Math.floor(k/N),j=k%N;A[i].set(j,v);if(!A[j].has(i))A[j].set(i,0);}
 while(true){
  const Q=[s],P=new Int32Array(N).fill(-1);P[s]=s;
  for(let q=0;q<Q.length&&P[t]<0;q++)for(const [j,v] of A[Q[q]])if(v>0&&P[j]<0){P[j]=Q[q];Q.push(j)}
  if(P[t]<0){
   let last=0,x=[];for(let i=1;i<=n;i++){let y=0;for(let a=1;a<=n;a++)y+=+(P[I(i,a)]>=0);x.push(2*(y-last)-1);last=y;}
   return x;
  }
  let d=Infinity;for(let j=t;j!==s;j=P[j])d=Math.min(d,A[P[j]].get(j));
  for(let j=t;j!==s;j=P[j]){const i=P[j];A[i].set(j,A[i].get(j)-d);A[j].set(i,A[j].get(i)+d);}
 }
}
function score(x,terms,H){
 const y=[0];for(const a of x)y.push(y.at(-1)+a);
 return terms.reduce((a,[u,v,w])=>a+w*(y[v]-y[u])**2,0)+2*x.reduce((a,b,i)=>a+b*H[i],0);
}
let checks=0, seed=319;
function rnd(m){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>10)%m}
for(let n=2;n<=9;n++)for(let rep=0;rep<24;rep++){
 const T=[],H=Array.from({length:n},()=>rnd(41)-20);
 for(let i=0;i<n;i++)for(let j=i+2;j<=n;j++)T.push([i,j,rnd(11)]);
 const words=Array.from({length:1<<n},(_,k)=>Array.from({length:n},(_,i)=>2*((k>>i)&1)-1));
 for(const f of [{},{[1+rnd(n-1)]:1},{[1+rnd(n-1)]:0}]){
  if(Object.keys(f).length)f[+Object.keys(f)[0]+1]=Object.values(f)[0];
  const good=x=>Object.keys(f).every(i=>x[i-1]===2*f[i]-1);
  const x=cut(n,T,H,f);
  if(!good(x)||score(x,T,H)!==Math.min(...words.filter(good).map(x=>score(x,T,H))))throw Error([n,rep,x,f]);
  checks++;
 }
}
console.log(checks);
```
