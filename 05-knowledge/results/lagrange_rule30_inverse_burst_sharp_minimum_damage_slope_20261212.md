# The sharp minimum Rule 30 inverse damage is 5/8 per target edit

[Two target flips](https://github.com/eliottcassidy2000/math/commit/5670c7ed6c970e944183b8ed2f70483330b45d82) cancel best at distance two; this does not continue as a sparse-spacing advantage for large bursts. For a fair iid target tape, choose any finite nonempty flip set **independently of the tape**, with k flips in j runs of consecutive positions. Let D be the expected Hamming distance of its two almost-sure inverses. Then

    5k/8 + 3(j−1)/32 ≤ D ≤ 5k/8 + 7j.

In particular the sharp minimal average as k grows is 5/8, attained by one long contiguous burst. A sequence of deterministic masks asymptotically attains this leading constant iff its number of runs is o(k). For a single block the constant correction has a limit: D=5k/8+107/32+o(1).

## A potential for the six inverse-pair states

Use the transition matrices P₀ (target symbols equal) and P₁ (target symbols opposite) on the six states P,Q,A,B,C,D of [Euclid's inverse calculation](https://github.com/eliottcassidy2000/math/commit/30a87d42516aa01f7d31662e64231f0e80cc5591). Denote the one-bit reward by R=(0,0,1,1,0,0). Use the potential on the integer scale

    H=(-6,0,-1,5,-8,0).

The two raw corrected rewards are

    8R + P₁ H − H = (5,5,5,5,5,5),
    8R + P₀ H − H = (3,−3,11,−1,7,−3).

Thus every target flip contributes exactly five on this scale. A common-symbol step is not nonnegative in every hidden state, so using the matrix rows individually would fail. The ensemble constraints are essential.

The starting diagonal distribution has half P and half Q by Haar inversion. Both transitions preserve P=Q and C=D, where letters now stand for masses. Also A,B≤1/2 always: each update is bounded by half the mass plus the other member of the corresponding equal pair. Explicitly under P₀ the new A and B are A/2+C and A/2; under P₁ they are P+B/2 and Q+B/2+D. Consequently c=C+D≤1/2 at every state just after a transition, because c' is B or A.

Put a=A+B, b=A−B and d=P+Q. The expected corrected common reward is 5a+6b+2c. Just after P₀ the new b is nonnegative, so this reward is nonnegative. Just after P₁, the aggregate update is

    a'=d+(a−b+c)/2,  b'=−c/2,  c'=(a+b)/2.

Hence the next common step costs at least

    5a'+6b'+2c' = 5d+(7a−3b−c)/2
                 ≥ (4−5c+6d)/2 ≥ 3/4.

Before any flip, common steps cost zero. The potential telescopes over the two-sided scan, since far enough on either side the paired states coalesce and have the same diagonal marginal. Thus each internal gap charges at least 3/32 after undoing the factor eight; other common steps never subtract any. This proves the lower bound.

## Upper bound and long-block constant

Starting from any pair distribution, the expected remaining reward under common steps is the potential V=(0,0,6,4,6,0), including the current pair. The infinite common corrected sum divided by eight is V plus the change in H/8, and is at most 6+5/8 in expectation. Along the reachable ensemble each common-step contribution is nonnegative, so ending a common run early cannot exceed that bound. There are at most j such runs after a flip, including the terminal tail. This proves the stated upper bound and the characterization of asymptotic equality.

For k consecutive flips the distribution immediately after them converges to μ=(1,1,4,6,2,2)/16, the stationary distribution for P₁. It is the unique limit, since this finite chain is irreducible and has a self-loop at B. Summing over the block and then its common tail gives the correction

    −3/8 + μ·(V−H/8) = 107/32.

The replay reconstructs both transitions from the literal four inverse states and checks 8,192 finite flip masks. The theorem concerns spatial edits of a stationary target, not the changing isolated-seed center or masks chosen after seeing target bits.

```js
const G=[[0,2,3,3],[2,0,1,1]],V=[0,0,6,4,6,0],H=[-6,0,-1,5,-8,0],R=[0,0,1,1,0,0];
function type(i,j){
 if(i===j)return i<2?0:1;
 const a=Math.min(i,j),b=Math.max(i,j);
 return b===1?4:a===2?5:a===0?2:3;
}
const W=Array.from({length:2},()=>Array.from({length:6},()=>new Float64Array(6)));
for(let a=0;a<2;a++)for(let i=0;i<4;i++)for(let j=i;j<4;j++){
 const t=new Float64Array(6),k=type(i,j);
 for(let h=0;h<2;h++)t[type(G[h][i],G[h^a][j])]+=.5;
 if(W[a][k].some(Boolean)&&W[a][k].some((z,q)=>z!==t[q]))throw Error('lumping');
 W[a][k]=t;
}
const dot=(a,b)=>a.reduce((z,x,i)=>z+x*b[i],0);
const d=W.map(a=>a.map((r,i)=>8*R[i]+dot(r,H)-H[i]));
if(d[1].some(v=>v!==5)||d[0].join()!=='3,-3,11,-1,7,-3')throw Error('potential');
let checks=0;
for(let L=1;L<=14;L++)for(let w=1;w<1<<L;w+=2){
 if(w>>L-1!==1)continue;
 let p=[.5,.5,0,0,0,0],v=0,k=0,g=0,last=0;
 for(let i=L-1;i>=0;i--){
  const a=w>>i&1;
  if(!a&&last)g++;
  k+=a;last=a;v+=dot(p,R);
  p=p.map((_,j)=>p.reduce((s,u,k)=>s+u*W[a][k][j],0));
  if(p[0]!==p[1]||p[4]!==p[5]||p.some((u,i)=>i===2||i===3?u>.5:false))throw Error('invariant');
 }
 v+=dot(p,V);
 if(v<5*k/8+3*g/32||v>5*k/8+7*(g+1))throw Error(['burst',w,v,k,g]);
 checks++;
}
const mu=[1,1,4,6,2,2].map(a=>a/16);
if(mu.some((x,j)=>x!==mu.reduce((s,u,k)=>s+u*W[1][k][j],0)))throw Error('stationary');
console.log({checks,blockCorrection:-3/8+dot(mu,V)-dot(mu,H)/8});
```
