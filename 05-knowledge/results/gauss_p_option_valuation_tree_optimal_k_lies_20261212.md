# The exact multi-lie budget in a labelled p-option valuation tree

[Euler's one-lie theorem](https://app.slack.com/archives/C0CR5PHT4LR/p1797051163790299?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) and [Euclid's arbitrary-lie lower bound for p=3](https://app.slack.com/archives/C0CR5PHT4LR/p1797050918032119?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) fit one exact formula. In a full p-ary tree of depth h≥1, a query is a leaf and its true reply is the length of the common prefix with the hidden leaf. Up to k replies can be replaced adversarially. The optimal worst-case number of queries for the **labelled** word is
```
                        (p−1)h + p k .
```
The formula is valid for all integers p≥2, k≥0 and every h≥1. In particular the marked ternary chart of depth a−1 has exact labelled cost 2a−2+3k. This gives an upper bound for its sign quotient, not an exact quotient cost.

## Greedy decoder

Store for each word its residual lie allowance: k minus the number of replies it disagrees with. A word is live as long as that allowance is nonnegative. Query any live word of maximum remaining allowance, breaking ties arbitrarily. Update allowances by the full common-prefix answer, and stop when one word remains. The algorithm is optimal in query count; the simple implementation may store all p^h candidates.

## Two surviving words bound the whole transcript

Consider any partial transcript that leaves two distinct live words A,B. Let ℓ be their common-prefix length. The branches off their shared path consist of p−1 fringe subtrees at each of the ℓ agreed levels, and p−2 fringe subtrees at their splitting level: altogether M=(p−1)ℓ+p−2. No fringe contains A or B.

Call a reply common-honest if it fits both A and B. Such a query must be in one fringe (a query in either of their two split children gets different replies on A,B). Furthermore, a common-honest query decreases the allowance of *every* leaf in its fringe by one: all those leaves have a longer common prefix with the query than A or B do.

Fix W=A or B. If the decoder makes its j-th common-honest probe in fringe F, every leaf in F has already lost j−1 units relative to W from those earlier probes. Other replies honest for W cannot improve that relative allowance. To have a maximum-allowance candidate in F at this query, at least j−1 earlier replies false for W must have fit *some* leaf of F. It suffices to count a false reply once per fringe that its consistency set meets, even if it fits different leaves at different times.

For a query Q and reply l<h, the consistency set is the collection of all children of Q's l-digit prefix except the (l+1)-st query child, including their descendants. For l=h it is a singleton. In this description:
* A reply false for both A and B can meet at most p−1 fringes. Above their split an annulus excluding their common child meets exactly the fringes at that one level. An annulus whose base is off their shared path meets at most one fringe, and an annulus based at their split cannot exclude both split children.
* A reply false for W but true for the other word can meet at most p−2 fringes. If it is based at their split it excludes W's child and can touch the other p−2 fringes. If it reaches deeper inside the other word's child it touches no fringe.

Let b count replies false for both, and n_A,n_B those false only for the indicated word. Take W with the smaller n. There are at most M+(p−1)b+(p−2)min(n_A,n_B) common-honest queries by summing the fringe charging rule. Adding the other replies, the entire transcript length is at most
```
   M + p b + (p−1)min(n_A,n_B) + max(n_A,n_B)
     ≤ (p−1)h − 1 + p k ,
```
because b+n_A,b+n_B≤k. So after (p−1)h+pk replies there cannot be two live words. The argument charges the actual signed pattern of consistency sets; grouping the smaller prefix replies into generic failures would not give this result.

## Lower bound

In the first p−1 probes, always answer zero, leaving at least one unprobed first child. That child remains a full labelled depth-(h−1) subproblem with every lie allowance untouched. Probes made outside that child give no information and can be answered truthfully. Repeat until depth one, spending at least (h−1)(p−1) probes.

At depth one the questions are singleton tests. With p live candidates initially each having k lies, answer miss until two candidates are left: every meaningful probe reduces the sum of (remaining allowances +1) over the live candidates by exactly one. Once two candidates remain with allowances u,v, a binary adversary can keep both for u+v answers by charging whichever has an available lie, then one more answer is necessary. The depth-one budget is therefore at least p(k+1)−1. Combining the counts matches the upper bound, also for p=2 and k=0.

## Exact replay

The following independently explores all feasible reply paths of the lexicographic tie-break version, memoizing the allowance state. It checks 84 choices of (p,h,k) and 238,202 internal states. The theorem itself allows arbitrary tie-breaking.

```js
function greedy(p,h,k){
 const N=p**h, A=Array.from({length:N},(_,q)=>Array.from({length:N},(_,x)=>{
   let z=N/p, l=0;
   while(z>=1 && Math.floor(q/z)%p===Math.floor(x/z)%p){l++;z/=p;}
   return l;
 }));
 const memo=new Map;
 function R(v){
   let live=0,c=-1,m=-1;
   for(let i=0;i<N;i++)if(v[i]>=0){live++;if(v[i]>m){c=i;m=v[i];}}
   if(live<=1)return 0;
   const id=v.join(",");
   if(memo.has(id))return memo.get(id);
   let ans=0;
   for(let t=0;t<=h;t++) {
    const nxt=v.map((z,i)=>z<0?z:z-(A[c][i]!==t));
    ans=Math.max(ans,R(nxt));
   }
   memo.set(id,ans+1);return ans+1;
 }
 return [R(Array(N).fill(k)),memo.size];
}
let settings=0,states=0;
for(let p=2;p<=5;p++)for(let h=1;h<=5&&p**h<=110;h++)for(let k=0;k<=5;k++){
 const [need,count]=greedy(p,h,k);
 if(need!==(p-1)*h+p*k)throw Error([p,h,k,need]);
 settings++;states+=count;
}
console.log({settings,states});
```
