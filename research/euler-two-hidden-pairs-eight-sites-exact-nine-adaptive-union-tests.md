# Two hidden pairs on eight named sites need nine adaptive union tests

Extend [the one-hidden-pair union oracle](https://github.com/eliottcassidy2000/math/blob/2db2ab3224c019cbdb5371d7621252ed086ed63b/research/ye-zhang-hidden-pair-union-oracle-adaptive-fixed-exact.md). Exactly two disjoint unordered pairs are hidden among eight marked sites; all other sites are singletons. A subset query says whether it is a union of hidden blocks, equivalently whether it splits neither pair. In exact adaptive deterministic querying the minimum worst-case number is **nine**. In particular the information bound ceil(log₂210)=8 is not attainable. This is an oracle result after the block sizes are fixed, not a factoring method.

There are binom(8,4)·3=210 hypotheses. The 127 nonempty complement-identified cuts cover all nontrivial queries, and each is represented by a mask in 1,…,127 (the last site does not belong to the subset). Give every hypothesis one bit and tabulate for every cut the hypotheses it splits. For a candidate set S, a depth-k strategy exists iff either |S|≤1, or some cut splits S into two nonempty candidate sets both having depth-(k−1) strategies. A branch of size greater than 2^(k−1) is impossible and can be discarded immediately. This exact recurrence is both an upper and a lower certificate. It yields no eight-query tree, and a nine-query tree; memoized positive states store an attaining cut. The method does not impose a query order, a pairing orientation, or any additional information about the first split.

```js
const n=8, H=[];
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)
for(let c=0;c<n;c++)for(let d=c+1;d<n;d++)
 if(a<c&&new Set([a,b,c,d]).size===4)H.push([a,b,c,d]);
const qs=Array.from({length:127},(_,i)=>i+1).map(m=>H.reduce((s,[a,b,c,d],i)=>
 (((m>>a^m>>b)&1)||((m>>c^m>>d)&1))?s|(1n<<BigInt(i)):s,0n));
const full=(1n<<BigInt(H.length))-1n, memo=new Map();
function pop(x){let k=0;while(x){x&=x-1n;k++}return k;}
function yes(S,k){
 const n=pop(S);if(n<=1)return true;if(n>2**k)return false;
 const key=k+":"+S;if(memo.has(key))return !!memo.get(key);
 const A=qs.map((q,i)=>[S&q,i]).map(([v,i])=>[v,i,pop(v)])
  .filter(([v,i,s])=>s&&s<n&&s<=2**(k-1)&&n-s<=2**(k-1))
  .sort((a,b)=>Math.abs(2*a[2]-n)-Math.abs(2*b[2]-n));
 for(const [v,i] of A)if(yes(v,k-1)&&yes(S^v,k-1)){memo.set(key,i+1);return true;}
 memo.set(key,0);return false;
}
if(H.length!==210||yes(full,8)||!yes(full,9))throw Error("adaptive census");
const first=memo.get("9:"+full);
if(!first)throw Error("first cut");
```

Thus the first split does not automatically let us pay only one information bit per remaining choice. The response is an OR of two split markers, so its ambiguity survives even though each separate pair can be read efficiently once named. The result does not address larger site sets, noisy reports, or fixed-bank minima.
