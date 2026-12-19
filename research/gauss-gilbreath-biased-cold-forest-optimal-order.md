# Biased cold certification: a spanning tree suffices, but Huffman order can lose

[Littlewood's endpoint-XOR graph](./littlewood-gilbreath-overlapping-dyadic-cold-certificates.md) supplies the exact worst-case number of reads after contracting trusted cold edges. Here is an expected-cost extension in the unrestricted endpoint-bank model, where a comparison between any two target components is available. The original endpoint labels are iid Bernoulli(p); condition on the already trusted cold components. This is not an assertion that every edge can be read by a particular physical dyadic scanner, and there is no prime-gap sampling assumption.

If trusted components have sizes a₁,…,a_s, the conditional probability all labels in one component are 1 is p^a/(p^a+(1−p)^a). Distinct components are independent. To decide whether every target is cold, stop at the first hot read. On the all-cold branch every useful query merges two components. Equivariance under within-component permutations means only the multiset of sizes matters. Put f(v)=p^v+(1−p)^v. For a fixed merge sequence, the probability of surviving to a partition with sizes b₁,…,b_t equals ∏ f(b_i)/∏ f(a_i). Sum over partitions before each of the s−1 reads. Feedback does not create any other nonterminal branch: every positive answer stops. Thus this sum is also the exact adaptive optimum after minimizing over merge sequences.

When p=1/2 the product at a fixed step depends only on the number of components; all schedules cost 2−2^(2−s). Under bias, merging the two smallest components optimizes the immediate probability of passing, because the agreement probability = (1+tanh(βa)tanh(βb))/2 where β=(1/2)log(p/(1−p)); swap p and 1−p if necessary. It does NOT optimize the full expected cost.

At p=3/5, initial component sizes (1,3,4,4), smallest-first costs 3,220,497/1,646,575; the schedule 1+4, 3+4, 5+7 costs 3,216,825/1,646,575 and is optimal. With 20 singleton components, smallest-first costs 198721339701919/95367431640625, whereas the exact optimum is 198721304865229/95367431640625. The numerator savings are small in the latter example, but positive with exact arithmetic, not a simulation artifact.

Replay for p=3/5: use F(v)=3^v+2^v and replace ∏f by ∏F; the common powers of 5 cancel in the conditional problem. The denominator at (1,3,4,4) is ∏F=5·35·97²=1646575. At 20 singletons it is 5^20. The recurrence G(B)=∏F(b)+min_{i<j}G(merge_(ij) B) with G(singleton)=0 is exact. Below is the integer replay.

```js
const F=n=>3n**BigInt(n)+2n**BigInt(n);
const memo=new Map();
function go(a,greedy=false){
 if(a.length===1)return 0n;
 const key=Number(greedy)+":"+a.join();
 if(memo.has(key))return memo.get(key);
 let best;
 for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++){
  if(greedy&&(i!==0||j!==1))continue;
  const b=a.filter((_,l)=>l!==i&&l!==j).concat(a[i]+a[j]).sort((x,y)=>x-y);
  const v=go(b,greedy);
  if(best===undefined||v<best)best=v;
 }
 const v=a.reduce((x,b)=>x*F(b),1n)+best;memo.set(key,v);return v;
}
const x=[1,3,4,4],y=Array(20).fill(1);
if(go(x)!==3216825n||go(x,true)!==3220497n||
   go(y)!==198721304865229n||go(y,true)!==198721339701919n)throw Error("certificate");
```

Archive transfer: the cut-bank forest fixes worst-case reads; the cap-two biased cluster law fixes component weights; the old scheduling menu distinguishes a greedy next choice from the global weighted objective.