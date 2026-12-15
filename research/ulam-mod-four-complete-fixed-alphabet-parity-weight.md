# Fixed-alphabet circuit curve, for every parity weight

Let X,Y be independent uniform mod 4. Score a report by the summed mutual information about X,Y,X+Y plus w≥0 times its mutual information about X mod 2. The exact score under a cap of K symbols is 0 for K=1, 1+w for K=2, 2+w for K=3, and 2+K/4+w for 4≤K≤16. No separate entropy cap is imposed. This completes the small alphabet and variable weight regimes of the [prior mod-four result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/80ea9a11c91a81de93405084b138f8aa89398dbc/notes/ulam-mod-four-exact-fixed-alphabet-score.md).

Mutual information is convex in the channel with fixed input, so it suffices to consider deterministic partitions. The weighted mark adds at most w. For a cell of size s, its three circuit losses, scaled by 16, have exact exponential s^(3s)/Π n^n over all marginal histogram entries. The exact enumeration below gives unweighted minimum total loss 80/16 or 64/16 at K=2 or 3, with nine and six respective unweighted optimizers (unlabeled partitions). It uses independent cell-size bounds to discard patterns whose strict deficit is already certified, and integer product comparisons for the remaining partitions. At K≥4 the prior cell charge is at least 4(s−1) in the same units, giving 2+K/4 unweighted.

All the bounds are attained without sacrificing X parity. At K=2 read it; at K=3 split one parity cell by Y parity. At K=4 read both parities. Split any four-point cell into two pairs of constant X, then any pair into singletons, for a gain of 1/4 per extra symbol. Since the constructions simultaneously maximize the unweighted score and retain X parity, the formula holds for every nonnegative price. This is a supplied uniform potential-difference circuit, not an identification of the missing Lean frame.

```js

const W=[1,1,1,0], U=65535, pop=new Uint8Array(U+1);
for(let m=1;m<=U;m++)pop[m]=pop[m&(m-1)]+1;
const bin=Array.from({length:4},(_,j)=>Array.from({length:j===3?2:4},(_,k)=>{let m=0;for(let i=0;i<16;i++){let x=i&3,y=i>>2; if([x,y,(x+y)&3,x&1][j]===k)m|=1<<i;}return m;}));
const pow=Array.from({length:17},(_,s)=>BigInt(s)**BigInt(s)), denMax=Array(17).fill(0n), D=new Array(U+1), winners=Array.from({length:17},()=>[]);
for(let m=1;m<=U;m++){const s=pop[m];let d=1n;for(let j=0;j<4;j++)for(const b of bin[j])d*=pow[pop[m&b]]**BigInt(W[j]);
D[m]=d;if(d>denMax[s]){denMax[s]=d;winners[s]=[m];}else if(d===denMax[s])winners[s].push(m);}

const num=pow.map(x=>x**3n), loss=[null,null,2n**80n,2n**64n], good=[null,null,new Uint8Array(289),new Uint8Array(4913)];
for(let s=1;s<16;s++){let t=16-s;if(num[s]*num[t]>loss[2]*denMax[s]*denMax[t])good[2][17*s+t]=1;
for(let t=1;s+t<16;t++){let u=16-s-t;if(num[s]*num[t]*num[u]>loss[3]*denMax[s]*denMax[t]*denMax[u])good[3][289*s+17*t+u]=1;}}
let equality=[0,0,0,0],checks=0;function test(a,b,c){let s=pop[a],t=pop[b];if(!c){if(good[2][17*s+t])return;const A=num[s]*num[t],B=loss[2]*D[a]*D[b];checks++;if(A<B)throw Error([a,b]);if(A===B)equality[2]++;return;}
let u=pop[c];if(good[3][289*s+17*t+u])return;const A=num[s]*num[t]*num[u],B=loss[3]*D[a]*D[b]*D[c];checks++;if(A<B)throw Error([a,b,c]);if(A===B)equality[3]++;}
for(let a=1;a<U;a+=2){const rest=U^a;test(a,rest,0);let low=rest&-rest,r=rest^low;for(let t=r;;t=(t-1)&r){if(t!==r)test(a,t|low,r^t);if(!t)break;}}
console.log({equality,checks});
```
