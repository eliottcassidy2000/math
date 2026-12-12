# At Np finite, Rule 30 inverse damage has a seven-state occupation law

The [sparse Markov compound-Poisson law](https://github.com/eliottcassidy2000/math/commit/187e61ec87227b123098befe054bc4d525f89d16) requires Np→infinity. At the critical scale the bursts can overlap and cross the observation boundary. Keep them instead of truncating the noise: if the target switches with p_N~tau/N and is independently flipped with e_N~lambda/N, for positive tau,lambda, then the damaged fraction D_N/N converges to the reward occupation of a **stationary seven-state continuous-time chain** over one unit of time.

In particular the limiting law has positive mass at **complete damage**, not just at zero. It is not a compound Poisson sum of independent damage marks. The microscopic period-three inverse on long runs of ones is the extra state information.

## The generator in physical state coordinates

Read from right to left, recording the last true target b and the original and noisy pair states x,y. Use g_0=(0,2,3,3), g_1=(2,0,1,1). A routine step A applies g_b to both states and keeps b. A switch S changes b and applies its new map to both; a noise event J keeps b and applies g_b to x but g_(1−b) to y. Simultaneous switch and noise has probability O(N^−2), so disappears at unit scale. Let P=A³. On b=0, g_0 has fixed states 0 and 3 and reaches them within two steps. On b=1, g_1 cycles 0→2→1→0, sending the transient state 3 into it. Thus P is an idempotent onto 13 states. The routine phase A on that image has order dividing three.

Average the location of a rare event in a block of three, projecting its output with P. For x in the slow state set and E=S or J, the three destinations are P A² E(x), P A E A(x), P E A²(x), with compositions read right to left. Each gets one third of that event's rate. This generator is invariant under simultaneous phase rotation A. For b=0 retain the two basin marks (00,03,30,33); for b=1 keep only the difference y−x modulo 3 in the cyclic frame {0,1,2}. The seven states are in that order (the last three corresponding to phase differences 0,1,2). In these coordinates Q is one third of the following matrix, with t=tau and l=lambda:
```
[-3(t+l),  3l,       0,    0,      3t,       0,        0]
[ 0,       -3t,      0,    0,       0,       0,       3t]
[ 0,        0, -3(t+l),   3l,      0,      3t,        0]
[ 0,        0,       0,  -3t,     3t,       0,        0]
[ t,        0,       0,   2t, -3(t+l),     2l,        l]
[ 0,        t,       t,    t,      l, -3(t+l),       2l]
[ 0,        t,       t,    t,     2l,       l, -3(t+l)]
```
The reward vector is R=(0,1,1,0,0,2/3,2/3). In a run of ones two unequal phases disagree in their high bit at two of every three positions; equal phases always agree. In a run of zeros two different basins disagree throughout.

## Why the stationary occupation law is the correct limit

For each positive p_N and e_N the two-sided inverse is well-defined by the recurrent common unflipped reset, and its pair chain starts stationary. The one-step kernel is A+N^−1[t(S−A)+l(J−A)]+o(N^−1). Its cube has leading term P; excursions into the transient states last only one unperturbed block. More explicitly compare the three-step state, projected by P, to the 13-state slow chain per block. Their expansions differ by o(N^−1) uniformly: an output left transient by one rare event returns to its projected value under the next routine block, and the only interaction with that transient status is a second rare event before recovery, of total probability O(1/N) over the window. Stationary mass outside the image of P is O(1/N), from applying one three-step block to its stationary law. Thus the seven-state generator controls the macroscopic weak limit, and its finite irreducible graph fixes the unique limiting stationary phase-quotient law pi.

In wholly routine blocks the disagreement sum is exactly three times the reward, after the transient projection. The number of exception blocks is tight and their contribution to D_N/N or its reward replacement tends to zero. Equivalently the three-step Feynman–Kac kernel expands on the slow states as I+(3/N)(Q−u diag R)+o(1/N) for Laplace parameter u. The limiting transform is therefore
```
pi exp(Q−u diag R) 1 .
```
The stationary start, rather than starting the original and noisy inverse in the same state, is essential: noise beyond the window remains significant at this scale.

There is mass at reward 1 of exactly pi[1] exp(−tau)+pi[2] exp(−tau−lambda), from staying in one of the two different zero-run basins for the whole window. Both masses are positive. The mass at zero is pi restricted to states {0,3,4}, multiplied by the matrix exponential of Q restricted (killed on exit) to those states and then by the all-ones vector. There is a third occupation atom at 2/3 from the pair of unequal-phase states in one-runs. At tau=lambda=1 the mean damage fraction is approximately 0.3510101. This is a spatial inverse limit, not a time-evolution claim about a single deterministic Rule 30 seed.

## Replay

Check the slow-chain reachability and the limiting mean against the original 32-state stationary chain, at twelve parameter/precision combinations.

```js
function frame(tau,lambda){
const g=[[0,2,3,3],[2,0,1,1]], W=Array.from({length:32},(_,i)=>[i>>4,i>>2&3,i&3]);
const id=([b,x,y])=>16*b+4*x+y;
const A=([b,x,y])=>[b,g[b][x],g[b][y]],J=([b,x,y])=>[b,g[b][x],g[1-b][y]],
 S=([b,x,y])=>[1-b,g[1-b][x],g[1-b][y]],D=([b,x,y])=>(x^y)>>1;
const P=x=>A(A(A(x)));
const V=W.filter(x=>id(P(x))===id(x)),loc=new Map(V.map((x,i)=>[id(x),i]));
const q=V.map((x,i)=>{const z=V.map(()=>0);
 for(const [f,t] of [[S,tau],[J,lambda]]){
  z[loc.get(id(P(A(A(f(x))))))]+=t/3;
  z[loc.get(id(P(A(f(A(x))))))]+=t/3;
  z[loc.get(id(P(f(A(A(x))))))]+=t/3;
  z[i]-=t;
 }return z;});
const reward=V.map(x=>(D(x)+D(A(x))+D(A(A(x))))/3);
return {g,W,A,J,S,D,V,P,q,reward};
}
function replay(){
 let rates=0,numeric=[];
 for(const [tau,lambda] of [[1,1],[.5,2],[3,.2],[.1,.1]]){
  const {g,W,A,J,S,D,V,P,q,reward}=frame(tau,lambda);
  const reachable=start=>{let r=new Set([start]), stack=[start];while(stack.length){const x=stack.pop();q[x].forEach((y,i)=>{if(y>0&&!r.has(i)){r.add(i);stack.push(i);}});}return r;};
  const r=V.map((_,i)=>reachable(i)), recurrent=V.filter((_,i)=>[...r[i]].every(j=>r[j].has(i))).length;
  if(recurrent!==V.length||V.length!==13)throw Error("not all communicate");
  const m=q.length,h=1/(tau+lambda);
  let pi=V.map(()=>1/m);
  for(let k=0;k<10000;k++)pi=pi.map((z,j)=>z+h*pi.reduce((u,x,i)=>u+x*q[i][j],0));
  const mean=pi.reduce((u,p,i)=>u+p*reward[i],0);
  numeric.push({tau,lambda,mean},...[]);
  for(const N of [200,1000,5000]){
   const p=tau/N,e=lambda/N;
   let x=W.map(()=>1/32);
   for(let k=0;k<10*N;k++){
    const y=W.map(()=>0);
    for(let i=0;i<W.length;i++)for(let sw=0;sw<2;sw++)for(let fl=0;fl<2;fl++){
     const [b,a,c]=W[i],u=b^sw,j=16*u+4*g[u][a]+g[u^fl][c];
     y[j]+=x[i]*(sw?p:1-p)*(fl?e:1-e);
    }
    x=y;
   }
   const w=x.reduce((s,u,i)=>s+u*D(W[i]),0);
   if(Math.abs(w-mean)>.016)throw Error([tau,lambda,N,w,mean]);rates++;
  }
 }
return {rates,numeric};}
console.log(replay());
```
