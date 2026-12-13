# Exact randomized recovery with one row per quotient color

Assume exactly one nonzero transverse edit, the known binary baseline, and direct exact edge reads. There is **one row per color**, so q=2^d and d≥2. The minimax expected number of reads for recovering both the row and its form is
```
3q/4 − dq/[2(q−1)] + d−1/2 + d/(q−1) − 2/[q(q−1)] + q/[8(q−1)].
```
The last summand is the exact price of having no second row of the same color. The first terms are [Hadamard's formula with at least two rows per color](https://github.com/eliottcassidy2000/abstract-structures/blob/dbcd9fa8ca7b34486bfc0e7492c67c60a5c02cef/matrix-tournament/promised-transverse-edit-exact-randomized-recovery.md). In particular the four-row mean is **23/6**, also verified by enumerating all decision states.

## The first-phase obstruction and its sharp local cost

Under the uniform prior, a query on the all-negative transcript releases zero, one, or two packets of candidate forms. An endpoint with previous incident rank r releases either nothing or a packet of size 2^(d−r−1). Every row supplies one packet of each size in 1,2,4,…,w, where w=q/2. The usual lower bound on the summed continuation depth for an equiprobable batch of m candidates is
```
L(m) = m floor(log₂m) + 2m − 2^(floor(log₂m)+1)
```
for m≥1, and L(0)=0.

A q-candidate batch comes from two rank-zero endpoints of its first positive edge. Its forms at each endpoint are exactly those taking value one on the hit direction h. With one row per color, the only query from either endpoint in direction h is the hit edge, which is already known. Every subsequent informative first query therefore touches just one endpoint with a direction independent of h. Its positive part contains q/4 of the candidates, giving split q/4 versus 3q/4. Hence the continuation costs at least L(q)+q/4 summed over that batch. The bound is attainable: choose z independent of h. Query from the first candidate in direction z, then on a negative from the second candidate in direction z. Two negatives leave z=0 at either candidate. From the first candidate, direction h+z is then an exact endpoint separator. Once an endpoint is determined, d−2 more basis reads give the remaining free coefficients. The mean tail length is d+1/4.

## A supporting certificate despite the penalty at the largest batch

Let n_h count batches of size at least h, after sorting batches by size, which cannot increase the lower bound. As in Hadamard's argument, total summed cost is at least the common candidate count q(q−1) plus
```
Σ_h [binom(n_h,2) + (L(h)−L(h−1) + (q/4)·1_(h=q)) n_h] − 1.
```
The final −1 allows the one possible inferred candidate on the all-negative transcript, counted as a phantom unit batch. The penalty is exactly on n_q: no other batch has two rank-zero packets.

The minimizing target pairs all equal packets except for the last two unit packets, which are singles. Then n₁=dq/2+1, n₂=dq/2−1, and for 2^j<h≤2^(j+1), j≥1, n_h=(d−j)q/2. For the unpenalized objectives use their midpoint supporting slopes s_h^0=n_h+L(h)−L(h−1)−1/2, as in the two-lift proof. For the penalized objective change these slopes in the last layer w<h≤q:
- raise by 1/2 through h=3q/4;
- lower by 1/2 thereafter and add the penalty q/4 at h=q.

Each is a valid supporting slope. In d=2 also raise both initial slopes s₁ and s₂ by 1/2, still in their allowed intervals. The jump at q means the slope list itself need not be decreasing. However, no attainable batch size lies strictly between 3q/4 and q: the only way past 3q/4 is w+w. At every attainable batch size, the prefix sum of modified slopes coincides with that of a decreasing slope list: use the actual slopes through w, then use the constant last-layer midpoint plus 1/2 throughout the last layer. The prefix sums match through 3q/4 and also at q, where the lower slopes and the terminal penalty exactly compensate. The same is true at every twice-packet size.

Thus at all relevant arguments the slope prefix sum agrees with a concave function S with S(0)=0. Charge each packet a the price S(2a)/2: midpoint concavity proves S(a+b) pays for both in a pair, and concavity from zero proves S(a) pays for a single. Equal pairs and unit singles attain equality (the first two slopes are equal). This proves the target histogram globally minimizes the penalized objective, without assuming that a competing scan balances the endpoint ranks. The extra penalty at the target is (q/2)(q/4)=q²/8. Relative to the all-pairs histogram, using the final unit singles saves one summed query; the phantom correction saves another. Dividing by q(q−1) gives the claimed lower bound.

## Attainment

Use a uniformly randomized quotient basis and uniformly shuffled perfect matchings. After a hit in phase one, use the explicit tail above. At a hit in phase j≥2, a preceding basis direction u is known to evaluate to zero; from a candidate endpoint, the edge in direction h+u separates the candidate rows because the functional must take value one on h+u, and that edge is different from the hit edge. Use the remaining d−j basis questions once the row is known. If only the last matched edge can still hit, its endpoints are the only two candidates and their form is known; skip that necessarily positive read and do the separating read directly. Randomization under the affine color group makes the risk uniform across all hidden row-form pairs. The first-phase probability is q/[2(q−1)], so its 1/4 mean penalty is exactly q/[8(q−1)]. This completes the minimax equality for one lift; unchanged or multiple edits are not part of the promise.

## Exact replay

```js

function check(d){
 const q=2**d,w=q/2,nt=h=>h===1?d*q/2+1:h===2?d*q/2-1:(d-Math.floor(Math.log2(h-1)))*q/2;
 const diff=h=>h===1?0:h===2?2:Math.floor(Math.log2(h-1))+2;
 let S=[0],C=[0],previous=Infinity;
 for(let h=1;h<=q;h++){
   const mid=2*(nt(h)+diff(h))-1;
   const s=d===2&&h<=w?mid+1:h<=w?mid:h<=3*q/4?mid+1:mid-1+(h===q?q/2:0);
   const slope=d===2&&h<=w?mid+1:h<=w?mid:mid+1;
   const center=2*(nt(h)+diff(h)+(h===q?q/4:0));
   if(s<center-2||s>center||slope>previous)throw Error([d,h,s,center,slope,previous]);
   S.push(S.at(-1)+s);C.push(C.at(-1)+slope);previous=slope;
 }
 for(let a=1;a<=w;a*=2){
   if(S[a]!==C[a]||S[2*a]!==C[2*a]||2*S[a]<S[2*a])throw Error(["single",d,a]);
   for(let b=1;b<=a;b*=2)
    if(S[a+b]!==C[a+b]||2*S[a+b]<S[2*a]+S[2*b])throw Error(["pair",d,a,b]);
 }
 let objective=0;
 for(let h=1;h<=q;h++){const n=nt(h);objective+=n*(n-1)/2+(diff(h)+(h===q?q/4:0))*n;}
 const states=q*(q-1);
 const claimed=3*q/4-d*q/(2*(q-1))+d-1/2+d/(q-1)-2/states+q/(8*(q-1));
 if(Math.abs((states+objective-1)/states-claimed)>1e-9)throw Error([d,claimed,(states+objective-1)/states]);
}
for(let d=2;d<=12;d++)check(d);

// Exact complete decision-tree check on the four-color board.
const q=4,edits=[];
for(let x=0;x<q;x++)for(let a=1;a<4;a++)edits.push([x,a]);
const masks=[];
for(let x=0;x<q;x++)for(let y=x+1;y<q;y++)masks.push(edits.reduce((z,[i,a],k)=>z+(((i===x||i===y)&&((0x6996>>((x^y)&a))&1))?1<<k:0),0));
const lim=1<<edits.length,dp=new Int32Array(lim);
for(let s=1;s<lim;s++){
 let m=0;for(let t=s;t;t&=t-1)m++;
 if(m<=1)continue;
 let best=1e8;for(const a of masks){const b=s&a,c=s^b;if(b&&c)best=Math.min(best,m+dp[b]+dp[c]);}
 dp[s]=best;
}
if(dp[lim-1]!==46)throw Error(dp[lim-1]);

```
