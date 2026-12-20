# The two Gold32 completions create mixed shortest paths

The [median completion](https://github.com/eliottcassidy2000/math/blob/ef8d37d9506a2a96de6275bf7b0a8246397347d1/research/hadamard-gold32-minimal-comparison-median-completion.md) adds 28 cyclic tournaments to the 42-core bridge register. The [transitive convex completion](https://github.com/eliottcassidy2000/math/blob/eda028f433d17d6767085170a10043a06cda4af1/research/shannon-gold32-median-convex-tournament-closures.md) instead adds 30 actual permutations. In the induced **100-state union**, there are **3,884** shortest paths across the original components that use additions from *both* completions, spread across exactly **72 of the 144** core endpoint pairs. They are absent even if one separately lists all the shortest paths in each completion.

| Types of added states actually visited | Number of routes |
|---|---:|
| neither | 1694 |
| only transitive | 2700 |
| only cyclic | 6558 |
| both | 3884 |

This refines [the comparative route census](https://github.com/eliottcassidy2000/math/blob/a720949a927ef3194b09136ef2e244fc6a3447a0/research/nemenyi-gold32-geodesic-mass-and-two-bridge-law.md): the two completions have complementary paths, and their union allows crossover between the added states, not just a choice of which path list to use.

## Exact endpoint selector

Use a,b,c,d,e,f for 340,543,1564,782,603,1865. Write a small endpoint S as [a,b] c d [e,f] and a large endpoint T with blocks [a,c,d][b,e,f]. Let h be the Kendall distance of the first block of T from acd, and let f* be the **second** member of the final pair in S. The exact finite criterion is:
```
A mixed geodesic exists iff h=3 or (h>0 and f* precedes b in T).
```
Thus h=0 never mixes, h=3 always does, and each of the four intermediate first-block orders admits exactly half of the second-block orders for either choice of S's last pair. This gives 4·(6+4·3)=72. The largest mixed count is **893**, attained for example at S=bacdfe, T=dcaefb. That pair has (140,331,940,893) routes of the four types. An opposite free-tail orientation multiplies each by ten, because all four types have the same base distance nine and the tail flip does not change the type.

## Exact replay

Encode a state by the fifteen named comparisons. Every shortest route toward the target flips one remaining differing bit at each step. Count it by a two-bit visited flag: transitive addition, cyclic addition, both, neither. The recurrence on this directed acyclic graph checks all endpoint pairs, including the criterion. The realizable orders and the cyclic states here are exactly those from the two canonical completions, not a new relaxation of the original trace optimization.

```js
const observed=(()=>{
const P=a=>a.length?[...a].flatMap((x,i)=>P(a.slice(0,i)+a.slice(i+1)).map(y=>x+y)):[""];
const K=(a,b)=>{let n=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)n+=+(b.indexOf(a[i])>b.indexOf(a[j]));return n;};
const C=(n,k)=>{let v=1;for(let i=0;i<k;i++)v=v*(n-i)/(i+1);return v;};
function formula(s,t){
 const a=+(s[0]==="b"),f=s.slice(4),g=t.indexOf("e")<t.indexOf("f")?"ef":"fe",d1=K("acd",t.slice(0,3)),d=K(s,t);
 const after=x=>{let d2=K("b"+x,t.slice(3));return C(d1+d2,d1)*(d1===3?2:1)*(d2===3?2:1);};
 const B=f===g?0:after(g),A=after(f)+(1+a)*B;
 return [[A,B],[d*A,A+(d-1)*B,2*B]];
}const S=P("ab").flatMap(x=>P("ef").map(y=>x+"cd"+y)),T=P("acd").flatMap(x=>P("bef").map(y=>x+y)),B=["acbdef","acbdfe"],R=[...S,...T,...B];
const Q=P("abcdef").filter(s=>[..."acd"].every(x=>[..."ef"].every(y=>s.indexOf(x)<s.indexOf(y))));
const pc=x=>x?1+pc(x&(x-1)):0,pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push(["abcdef"[i],"abcdef"[j]]);
const code=s=>pairs.reduce((m,[a,b],i)=>m|(+(s.indexOf(a)>s.indexOf(b))<<i),0);
const M=new Set(R.map(code)),c0=code(T[0]),V=pairs.flatMap(([a,b],i)=>!("acd".includes(a)&&"acd".includes(b)||"bef".includes(a)&&"bef".includes(b))?[]:[1<<i]);for(let s of [0].concat(V.reduce((A,v)=>A.concat(A.map(w=>w^v)),[0])))M.add(c0^s);
function ledger(M,t){
 let A=[...M], F=new Map([[t,1]]);A.sort((a,b)=>pc(a^t)-pc(b^t));
 for(let x of A)if(x!==t){let n=0;for(let b=x^t;b;b&=b-1)n+=F.get(x^(b&-b))??0;F.set(x,n);}
 return F;
}
const U=new Set([...M,...Q.map(code)]),X=new Set(Q.map(code).filter(v=>!M.has(v))),Y=new Set([...M].filter(v=>!Q.some(x=>code(x)===v)));
let totals=[0,0,0,0],patterns={},newmax=0,witness;
for(let t of T){
 let a=[...U].sort((x,y)=>pc(x^code(t))-pc(y^code(t))), F=new Map([[code(t),[1,0,0,0]]]);
 for(let x of a)if(x!==code(t)){
  let h=[0,0,0,0],flag=X.has(x)?1:Y.has(x)?2:0;
  for(let d=x^code(t);d;d&=d-1){let f=F.get(x^(d&-d));if(f)f.forEach((n,j)=>h[j|flag]+=n);}
  F.set(x,h);
 }
 for(let s of S){let h=F.get(code(s)),d=K('acd',t.slice(0,3));
  if(!!h[3] !== (d===3 || (d>0 && t.indexOf(s[5])<t.indexOf('b'))))throw Error('criterion');
  h.forEach((n,i)=>totals[i]+=n);patterns[+(h[3]>0)]=(patterns[+(h[3]>0)]??0)+1;if(h[3]>newmax){newmax=h[3];witness=[s,t,h];}}
}
return {counts:[X.size,Y.size,U.size],totals,patterns,newmax,witness};
})();
if(String(observed.counts)!=="30,28,100"||String(observed.totals)!=="1694,2700,6558,3884"||
 observed.patterns[1]!==72||observed.newmax!==893)throw Error("closure path census");
console.log(observed);
```
