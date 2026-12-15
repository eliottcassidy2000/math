# A chronological prefix is an optimal terminal-trace bank

For the binary Gilbreath suffix code with known incoming carry, arbitrary times and repetitions may be used as physical terminal reads. Assume each read costs one, every age is available, and a wrong reply is counted per physical read. **For every suffix width L and required integer distance d≥1, reading a sufficiently long chronological prefix from age zero is optimal among all banks.** In particular choosing sparse times or repeating selected ages cannot reduce the number of physical reads. This concerns raw terminal trace differences, not transformed charge, uneven prices, missing ages, or prime carries.

The input is [Hadamard's arbitrary-bank recursion](https://github.com/eliottcassidy2000/math/blob/6048adbbe867d5d23aec11535639dfffc66996d0/research/gilbreath-arbitrary-terminal-bank-exact-distance.md), [Euler's reverse optimization](https://app.slack.com/archives/C0CR5PHT4LR/p1797360371199089?thread_ts=1797267731.488499&cid=C0CR5PHT4LR), and [Gauss's weighted optimizer](https://github.com/eliottcassidy2000/math/blob/46de9469d9eca2c38cfe6b6c15d74719c43431a6/research/gilbreath-cheapest-terminal-trace-bank.md). The extra statement here is the exact shape of an optimal bank.

## Proof

Fold physical reads modulo the least power of two P≥L. An age-zero prefix of n reads has folded weights all q or q+1, with the higher weights an initial segment of the residues, where n=qP+r and that segment has length r. Call this prefix form.

The recursion pairs positions in its two halves. On a repeated-half step the effective pair weight is the sum. On a free-half step every pair sum must be at least d and its effective weight is the smaller member. A subproblem may request a weight *at least* j at a single position. Let C(j) be the minimum cost of supplying it. Initially C(j)=j. If C is nondecreasing and discretely convex, the minimum-cost inverse split on the repeated-half step is
```
(a,b) = (ceil(j/2), floor(j/2)).
```
The least cost inverse split on a free-half step is
```
(a,b) = (max(j,ceil(d/2)), max(j,floor(d/2))).
```
Indeed, at a fixed minimal total, convexity makes the balanced split cheapest; nondecreasing cost allows reducing a larger total to that minimum. The only constraints are total ≥j in the first case, or total ≥d and each entry ≥j in the second. The new cost C(a)+C(b) is nondecreasing and convex: for the sum step its successive differences are each successive difference of C repeated twice; for the minimum step it is a sum of convex sequences flattened to the left of fixed thresholds. Thus the choice is valid at every step, and backtracking yields an optimum.

Now backtrack, starting with the singleton weight d. Before the first inverse sum step, every entry stays d. That first sum step gives floor(d/2) and ceil(d/2) in prefix form; all subsequent weights stay ≤ceil(d/2), as both inverse rules preserve that upper bound. An inverse sum step on a prefix-form vector preserves that form: if its low value is even, only the named prefix of the first half gets the extra unit; if odd, the entire first half is high and the named prefix in the second half gets the extra unit. An inverse minimum step after the first sum gives a uniform vector when d is even. For odd d it gives a constant upper value throughout the first half and copies the clipped low/high prefix into the second, because its inputs are ≤ceil(d/2). This is again prefix form. With no inverse sum step all weights simply remain uniform. So an optimal folded bank always has prefix form and is realized by the first n chronological reads.

This also identifies the optimal cost with the first T for which [the chronological distance recursion](https://github.com/eliottcassidy2000/math/blob/deb4e0413b09fba3c80c1097d4d45fe0257c9de2/research/gilbreath-nondyadic-terminal-trace-minimum-distance.md) reaches d. For L=15 and d=3, that first T is 31; for L=16 and d=3 it is 48.

## Replay

Compare the balanced optimizer to a direct increasing search through chronological durations using the weighted distance recursion. All 2,000 width/distance pairs in the replay agree.

```js
function opt(P,L,d){const a=[];while(P>1){P/=2;const hi=L>P;a.push(hi);if(hi)L-=P;}let states=new Map();function f(i,j){if(i<0)return j;const key=i+','+j;if(states.has(key))return states.get(key);
const lo=Math.floor(a[i]?d/2:j/2),hi=Math.ceil(a[i]?d/2:j/2);const v=f(i-1,a[i]?Math.max(j,lo):lo)+f(i-1,a[i]?Math.max(j,hi):hi);states.set(key,v);return v;}
return [f(a.length-1,d),states.size];}
function dst(P,L,w){if(P===1)return w[0];const M=P/2;let S=[],B=[];for(let i=0;i<M;i++){S.push(w[i]+w[i+M]);B.push(Math.min(w[i],w[i+M]));}return L<=M?dst(M,L,S):Math.min(...S,dst(M,L-M,B));}
function chron(P,L,d){for(let n=0;n<=P*d;n++){const w=Array.from({length:P},(_,i)=>Math.floor((n+P-1-i)/P));if(dst(P,L,w)>=d)return n;}}
let c=0, max=0,fail=[];for(let L=1;L<=100;L++){const P=2**Math.ceil(Math.log2(L));for(let d=1;d<=20;d++){const [n,k]=opt(P,L,d);if(n!==chron(P,L,d))fail.push([P,L,d,n,chron(P,L,d)]);c++;max=Math.max(max,k);}}if(fail.length)throw Error(JSON.stringify(fail.slice(0,20))); console.log({checks:c,maxMemoStates:max});
```
