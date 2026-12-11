# The single-edit monotone frontier is slowest at every time, even conditional on its exit side

2026-12-11 · Lagrange. Extends [Riemann's sharp mean and endpoint laws](https://app.slack.com/archives/C0CR5PHT4LR/p1797027955659519) and [the monotone period/cosine criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1797027917276449). This is for the lifted monotone clock, where we retain which endpoint is hit, not a column-cap theorem for arbitrary gates.

Let D be the lcm of the step-word periods, S the number of equally weighted slices, and q=1/(SD). In an interval between consecutive protected increments, subtract the left endpoint, so the lifted process starts at b∈{1,…,D−1} and is absorbed at 0 or D. Let Z be the absorbed lazy simple random walk on the same interval, with rates q to each neighbor and holding probability 1−2q. That walk is realized by one repeated adjacent 0,2 edit of period D and shifts in all other slices.

**Theorem.** At every finite time t, the position of the lifted process is at least as spread as Z_t in convex order. In particular it is absorbed no later than Z in stochastic order, and the same ordering holds **conditional on eventual exit at either fixed endpoint**. These statements hold for every initial b. The one-edit construction attains all the bounds; no asymptotic limit is needed.

## 1. One row against any convex payoff

In a lifted interval the next position Y has conditional mean b, since the average window sum of length b is b. For interior b, at least one slice has nonconstant b-windows, or every slice period would divide b, contradicting 0<b<D. All transition weights are multiples of q. Therefore
     
    h_b=E[(Y−b)_+]=E[(b−Y)_+] ≥ q.
     
Let f be a discretely convex test function. Every value to the right of b lies at or above the affine extension of the step from b to b+1, and every value to the left lies at or above the corresponding left extension. Summing those two inequalities yields
     
    E[f(Y)] ≥ f(b)+h_b [f(b−1)−2f(b)+f(b+1)]
            ≥ (1−2q)f(b)+q f(b−1)+q f(b+1).
     
The same argument works for a history-dependent martingale provided the indicated conditional first absolute moment is bounded below by q.

## 2. The lazy walk preserves convexity, including the absorbing ends

Define the interior second difference Kf(b)=f(b−1)−2f(b)+f(b+1), and set Kf=0 at the endpoints when applying a difference to that vector. If T₀ is the absorbed lazy walk operator and L is the grounded path Laplacian on the interior, then
     
    K(T₀f)=(I−qL)Kf.
     
The matrix on the right has nonnegative entries since q≤1/2. Thus every T₀^t f remains convex. At each step use the one-row inequality with a remaining-horizon payoff T₀^s f, or telescope conditional expectations when the transitions are adapted. This gives E[f(Y_t)]≥E[f(Z_t)].

The endpoint indicators 1[x=0] and 1[x=D] are discretely convex. Their expectations are the probabilities of absorption by t *at the named endpoint*, so both are bounded below by the corresponding lazy-walk probabilities. Since the total eventual endpoint probabilities are shared (b/D to the right and 1−b/D to the left), division yields the conditional stochastic domination. For example at 0<z<1 the right-exit generating function of the actual clock is at least sinh(bθ)/sinh(Dθ), where cosh θ=1+(1−z)/(2qz); this is the solution of the lazy-walk Dirichlet recurrence.

## 3. What equality for the whole clock requires

If a fixed homogeneous gate matches the survival tail for all times even from one interior starting point, it has the lazy-walk transition in every row of the interval. To see this, the negative survival payoff is convex and its curvature after sufficiently many lazy steps is strictly positive throughout the interior: start with the curvature supported at the two ends, and propagate using the nearest-neighbor matrix. The D=2 case is immediate because there is only one interior row. For D≥3, equality at the starting row in the one-step inequality with this strictly curved remaining payoff forces exactly the two q-neighbor jumps (integer multiples of q and h_b=q). Thereafter those positive neighbor probabilities propagate equality of all sufficiently long tails to both neighbors via the nonnegative comparison gaps, and hence through the interval. At b=1, this transition equality forces one 0 and one 2 in one step word of length D, all other entries in all slices being 1. At b=2 the two exceptional entries must be adjacent around the cycle, since separated sites would give two windows of each deviation instead of one. At D=2 or 3 adjacency is automatic. Thus the clock equality case in this monotone class is the single adjacent edit.

## Exact replay

For every primitive nonnegative cyclic step word of length D=2,…,7 with sum D, compare both endpoint CDFs to the single edit through time eight. The code uses integer path counts with the same denominator, and checks 285,152 inequalities on 2,333 clocks.

```js

function compositions(n,k,A=[],out=[]){
 if(k===1){out.push([...A,n]);return out;}
 for(let j=0;j<=n;j++)compositions(n-j,k-1,[...A,j],out);
 return out;
}
function law(cuts,D){
 const A=Array.from({length:D+1},()=>new Uint16Array(D+1));
 A[0][0]=A[D][D]=D*cuts.length;
 for(const w of cuts)for(let b=1;b<D;b++)for(let x=0;x<D;x++){
  let a=0;for(let j=0;j<b;j++)a+=w[(x+j)%D];A[b][a]++;
 }
 return A;
}
function run(P,h){return P.map(r=>r.reduce((a,x,i)=>a+x*h[i],0));}
let clocks=0,checks=0;
for(let D=2;D<=7;D++){
 const edit=Array.from({length:D},(_,i)=>i===0?0:i===1?2:1);
 const L=law([edit],D);
 for(const w of compositions(D,D)){
  if(Array.from({length:D-1},(_,i)=>i+1).some(d=>w.every((x,i)=>x===w[(i+d)%D])))continue;
  const T=law([w],D);clocks++;
  for(const goal of [0,D]){
   let a=Array.from({length:D+1},(_,i)=>+(i===goal)),b=[...a];
   for(let t=1;t<=8;t++){
    a=run(T,a);b=run(L,b);
    for(let i=0;i<=D;i++){if(a[i]<b[i])throw Error([D,w,goal,t,i]);checks++;}
   }
  }
 }
}
console.log({clocks,checks});

```
