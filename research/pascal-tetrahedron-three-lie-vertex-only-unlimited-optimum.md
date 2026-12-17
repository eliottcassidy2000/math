# The three-lie tetrahedron needs 12 adaptive reads even with unlimited replicas

Fix the same named Pascal component as in the [replica resource law](https://github.com/eliottcassidy2000/abstract-structures/blob/34343a6526455caba6b1df2d4773edcaf69b879b/research/pascal-tetrahedron-replica-resource-exact-fixed-law.md). The six edges can be tested by their six equality predicates and four vertex predicates. Even with **unlimited physical copies of all ten predicates**, three lies require at least **12 adaptive queries**. And **four physical copies of each vertex predicate, with no equality probes at all**, attain 12. This is tighter than the general sphere bound (which first permits 10), and shows exactly how sensitive the earlier 15-query result was to having only one vertex layer.

The certificate below does both comparisons. It allows reuse of a predicate in the unlimited model because each use can be at a new physical address. In the vertex-only model it retains the exact four multiplicities. In either case the hidden edge must be unique among the possibilities with 0,1,2,3 lies used. A state with h queries remaining needs at least Σ |A_j| Σ_(i=0)^(3−j) binom(h,i) distinct future transcripts. Beyond this prune, the lower bound uses both answer branches of every allowed predicate. For the upper bound, retain the first successful query in each state to reconstruct the decision tree. The code uses string keys for the entire inventory, layer tuple and depth.

```js

const edges=[3,5,6,9,10,12],tests=[...edges,7,11,13,14];
const M=tests.map(t=>edges.reduce((s,e,i)=>s|((t&e)===e?1<<i:0),0));
const ct=Array.from({length:64},(_,i)=>i.toString(2).replace(/0/g,"").length);
function solve(t,u,v,unlimited=false){
let cap=[...Array(6).fill(u),...Array(4).fill(v)],P=[1];for(let c of cap)P.push(P.at(-1)*(c+1));
let R=P.at(-1)-1,mem=new Map();
function rec(A,r,h){
if(ct[A.reduce((x,y)=>x|y)]<=1)return true;
if(h<=0)return false;
let q=0;for(let i=t;i>=0;i--){let sum=1,num=1;for(let j=1;j<=t-i&&j<=h;j++){num=num*(h+1-j)/j;sum+=num;}q+=ct[A[i]]*sum;}if(q>2**h)return false;
let key=[r,...A,h].join(",");
if(mem.has(key))return mem.get(key);
for(let i=0;i<10;i++)if(unlimited||Math.floor(r/P[i])%(cap[i]+1)){
  let m=M[i],n=63^m,rr=unlimited?r:r-P[i],a=A.map((x,j)=>(x&m)|((A[j-1]??0)&n)),b=A.map((x,j)=>(x&n)|((A[j-1]??0)&m));
  if(rec(a,rr,h-1)&&rec(b,rr,h-1)){mem.set(key,true);return true;}
}
mem.set(key,false);return false;
}
for(let h=9;h<=12;h++){mem.clear();if(rec([63,...Array(t).fill(0)],R,h))return [t,u,v,h,mem.size];}
return [t,u,v,null]
}
if(solve(3,1,1,true)[3]!==12)throw Error("unlimited");
if(solve(3,0,4)[3]!==12)throw Error("four vertex copies");
```

An exact finite model, not a statement about how many such physical addresses exist in a particular prime-gap array. The opposite-pair geometry controls fixed-distance banks, but in this adaptive three-lie case equality queries are unnecessary even when offered at no inventory cost.
