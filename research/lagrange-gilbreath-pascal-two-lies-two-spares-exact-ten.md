# Two outside toggles do not restore the nine-read two-lie bound

**FINITE-EXACT.** In the [four-toggle Gilbreath diagnostic](https://github.com/eliottcassidy2000/math/blob/1bdb970b9cbaf85efab0e28b739fdbb504a5e925/research/gilbreath-pascal-rise-clock-sharp-parity-witnesses.md), permit each query to use the four marked toggles and any subset of a **fixed pair** of outside coordinates. A pool cannot repeat on its branch. Exactly **ten** queries in the worst case are needed against two silently wrong reports and no erasures. The first seven need not be fixed and feedback can start immediately. This strengthens the [one-spare result](https://github.com/eliottcassidy2000/math/blob/1c82d9ea4dfc0f2bd4a75e3d69da400eff670f28/research/shannon-gilbreath-pascal-two-lies-one-spare-exact-ten.md). It does not settle arbitrary pools across all eight outside coordinates, and never uses raw-locality restrictions. The bound in fact also covers policies that choose a different pair on different branches, as long as each branch touches at most two outsiders in total.

### Adaptive choice of the pair does not help

Rename each new outsider to the first unused canonical label when it is first queried (if two arrive together, choose their order by their original names). This online bijection fixes all names previously used on the current branch. The bad-tape class is invariant under any full permutation of the outsider names, and all earlier query values and equality of query masks are preserved by every extension of the current bijection. Thus every feasible root-to-leaf transcript of the renamed tree pulls back through a full permutation of the outsiders on that branch, with exactly the same lie counts. The reference is invariant as well. If an adaptive policy never touches more than two outsiders on any branch, this turns it into a valid policy on one fixed pair, so nine still cannot work. A nine-query strategy, if one exists, must touch at least three outsiders on some branch.

### Exact reduction and search

Write the input difference as (x,u), where x is the four missing marks and u the two designated outsiders. The projected bad vectors are exactly wt(x)>wt(u). Every such vector is realized by a bad tape with all unobserved outsider bits off. Conversely any bad tape's projection satisfies this inequality. The 42 vectors split into 15 with no outsider, 22 with one, and 5 with two. The reference is zero.

The state has three masks A,B,C indexing alternatives that have two, one, or zero lies left, a reference lie balance g, and the set of used forms. For any queried form, each reply updates the masks by intersecting with its truthful half and dropping the other half down one grade. Both replies must be winnable. A state wins as soon as one side is impossible. A surviving competitor with b lies left cannot be separated from the reference in d<=b+g remaining reads: common transcripts can split disagreements between the two hypotheses online. If d=b+g+1, any next query must disagree truthfully with that competitor, since otherwise their shared truthful reply would reduce to the impossible case. These are the only early pruning rules.

Permuting named marks and separately the two outsiders leaves the problem invariant. This gives 14 possible nonzero first-query orbits, indexed by the two subset sizes. The zero form can be discarded: its truthful answer conveys nothing. In every orbit the matching first report is a losing branch at total budget nine; in every orbit the disagreeing first report alone is winnable. The exact two-outside search memoized 2,298,756 states with shared caching across first queries. Ten suffices by ignoring the two outsiders and using the [quotient-only ten-query policy](https://github.com/eliottcassidy2000/abstract-structures/blob/f169b0d417814e7c6ad87f24f1dbd97f2ad9523f/abstract-concepts/gilbreath-pascal-pooled-distinct-toggle-quotient.md).

### JavaScript replay

The output for S(9,2) has fourteen rows, each with first child -1; S(9,1) has nine. The zero/no-query successful return is 0, distinct from the losing return -1.

```js
function S(depth,m){
const B=Array.from({length:(1<<(4+m))-1},(_,i)=>i+1).filter(x=>pc(x&15)>pc(x>>4));
function pc(x){let c=0;for(;x;x&=x-1)c++;return c}
const ALL=(1n<<BigInt(B.length))-1n;
const T=Array.from({length:1<<(4+m)},(_,q)=>B.reduce((m,v,i)=>m|(BigInt(pc(q&v)&1)<<BigInt(i)),0n));
const memo=new Map();let steps=0;
function w(A,B,C,g,d,used){
 if(g<0||!(A|B|C))return 0;
 if(!d|| (A&&d<=g+2)||(B&&d<=g+1)||(C&&d<=g))return -1;
 const key=[A,B,C,g,d,used].join(',');
 if(memo.has(key))return memo.get(key);
 const tight=d===g+3?A:d===g+2?B:d===g+1?C:0n;
 for(let q=1;q<T.length;q++){
  if((used>>BigInt(q))&1n)continue; const t=T[q],u=ALL^t;
  if(tight&u) continue;
  const v=used|(1n<<BigInt(q));
  if(w(A&u,(B&u)|(A&t),(C&u)|(B&t),g,d-1,v)<0)continue;
  if(w(A&t,(B&t)|(A&u),(C&t)|(B&u),g-1,d-1,v)>=0){memo.set(key,q);return q}
 }
 memo.set(key,-1);steps++;return -1;
}
function rr(q){const t=T[q],u=ALL^t,v=1n<<BigInt(q);return [w(u,t,0n,2,depth-1,v),w(t,u,0n,1,depth-1,v)]}
let results=[];
for(let q of Array.from({length:m+1},(_,j)=>Array.from({length:5},(_,i)=>(((1<<j)-1)<<4)|((1<<i)-1))).flat().filter(Boolean)){results.push([q,rr(q),steps,memo.size]);if(results.at(-1)[1].every(x=>x>=0))break;}
return {results,n:B.length,memoSize:memo.size};
}
console.log(S(9,2));
```

The lower bound counts physically distinct forms in this restricted six-toggle span, not distinct restrictions to the original four marks. Invertibility of the Pascal transform transfers those forms to raw XORs without any transpose choice entering the computation. Raw locality and the full unbounded prime problem are outside scope.
