# The matched-channel 3δ/2 penalty is sharp relative to the matched star

There are two different questions. The [uniform envelope over all stars](https://github.com/eliottcassidy2000/math/blob/78b3e6c1e30dc0db2349a86a9891f66289f12a38/research/cauchy-broadcast-star-sharp-pair-marginal-stability.md) starts at the largest possible star gap, not the gap of a particular matched star. Relative to the *particular* matched star, [Euler's 3δ/2 upper bound](https://github.com/eliottcassidy2000/math/blob/88e2d3eb817e58f5625008d57e9d0bb436254c51/research/euler-broadcast-two-read-star-tv-stability.md) is attained, even at arbitrarily small δ.

Take a fair root, and under the matched star Q let the conditional plus probabilities at X,Y,Z be (18,15,14)/20 for root plus and (8,10,3)/20 for root minus. For a sign triple (x,y,z), add ε(xy−xz−yz) to its conditional probability at root plus and subtract it at root minus. This defines P, preserving each root–report marginal. At ε=1/800 every conditional probability remains strictly positive. In each root-labeled pair table, the conditional cell changes are ±2ε, hence its joint TV distance for (R,report,report) is δ=4ε=1/200.

The exact adaptive/fixed accuracies are:
- Matched star: 63/80 and 157/200, gap 1/400.
- Perturbed law: 317/400 and 313/400, gap 1/100.

So the increase is 3/400 = 3δ/2. The starter Y uses Z on minus and X on plus; the best fixed pair X,Z loses δ/2. On the segment from Q to P these same two selected policies are optimal at both endpoints (the replay can check all). The Bayes decision sign in each used cell also stays constant or is tied at an endpoint, by inspection of the exact integer tables. Each score is thus affine on the segment, and by convexity of the optimal scores the displayed policies remain optimal throughout. This yields equality at arbitrarily small δ without conflicting with the smaller uniform-envelope derivative.

```js
const S=Array.from({length:8},(_,i)=>Array.from({length:3},(_,j)=>2*(i>>j&1)-1));
const A=[[18,15,14],[8,10,3]];
const Q=A.map(v=>S.map(x=>x.reduce((w,b,j)=>w*(b===1?v[j]:20-v[j]),1)));
const P=Q.map((v,r)=>v.map((w,i)=>{const [x,y,z]=S[i];return w+(r===0?1:-1)*10*(x*y-x*z-y*z);}));
function acc(L,i,j,b){
 let v=0;for(const c of [-1,1]){
  const W=L.map(R=>R.reduce((s,m,k)=>s+(S[k][i]===b&&S[k][j]===c?m:0),0));
  v+=Math.max(...W);
 }return v;
}
function score(L){
 let fixed=[],adaptive=[];
 for(let i=0;i<3;i++){
  const J=[0,1,2].filter(j=>j!==i);
  for(const j of J)if(i<j)fixed.push(acc(L,i,j,-1)+acc(L,i,j,1));
  adaptive.push([-1,1].reduce((v,b)=>v+Math.max(...J.map(j=>acc(L,i,j,b))),0));
 }return [Math.max(...fixed),Math.max(...adaptive),fixed,adaptive];
}
const q=score(Q),p=score(P);
if(q[0]!==12560||q[1]!==12600||p[0]!==12520||p[1]!==12680||Math.min(...P.flat())<=0)throw Error([p,q]);

```
