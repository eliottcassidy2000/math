# The width-twelve Rule 30 alternating-center strip has gap growth below two

Continue the [six-site exact gap transfer](https://github.com/eliottcassidy2000/math/blob/e32f59574db152ea971a510809312f238f9e3bd5/research/rule30-period-two-six-column-gap-language.md). Enforce the evolution at w consecutive right sites, keep site w+1 free, and condition the center to alternate. Group two ticks into one sample and write each gap as the number of zeros between consecutive retained marks.

At **w=12**, the number of feasible length-n gap words is **O(λ^n) for an explicit λ<2**, even though each constant gap stream (1, 2, 3, or 4 repeated) is feasible. This is a growth bound **per gap**, not per tick, and does not rule out a period-two actual center. It shows why density alone cannot capture the restriction: all four constant gap choices still survive but arbitrary binary freedom over gap types need not.

| Strip width | Reachable nonempty subset states |
|---:|---:|
| 7 | 10 |
| 8 | 12 |
| 9 | 19 |
| 10 | 37 |
| 11 | 57 |
| 12 | 101 |

## Integer certificate

Let M be the adjacency on reachable subsets, counting one edge per distinct allowed gap letter. At width 12, set v=M^32·1. The replay below checks every integer inequality (Mv)_i<2v_i, with v positive. Thus λ=max_i (Mv)_i/v_i<2 and inductively M^n·1 is componentwise at most λ^n v, since v≥1. No floating-point spectral inference is used. The same replay checks the four constant streams by following each letter until a repeated state.

~~~js
function graph(w){
 const mask=(1<<w)-1;
 const F=(s,c,e)=>(((s<<1)|c)^(s|((s>>1)|(e<<(w-1)))))&mask;
 const G=Array.from({length:1<<w},(_,s)=>[...new Set([0,1,2,3].map(k=>F(F(s,0,k&1),1,k>>1)))]);
 const step=(S,b)=>[...new Set(S.filter(s=>(s&1)===b).flatMap(s=>G[s]))].sort((a,b)=>a-b);
 const U=step(Array.from({length:1<<w},(_,i)=>i),1);
 const Q=[U],seen=new Map([[U.join(),0]]),E=[];
 for(let i=0;i<Q.length;i++){
  let S=Q[i]; E[i]=[];
  for(let g=1;g<=4;g++){
   S=step(S,0); const R=step(S,1), k=R.join();
   if(R.length&&!seen.has(k)){seen.set(k,Q.length);Q.push(R);}
   E[i].push(R.length?seen.get(k):-1);
  }
  if(step(S,0).length)throw Error("fifth zero unexpectedly feasible");
 }
 return E;
}
const E=graph(12);
if(E.length!==101)throw Error("subset count");
const mv=v=>E.map(R=>R.reduce((s,j)=>s+(j<0?0n:v[j]),0n));
let v=Array(E.length).fill(1n);
for(let j=0;j<32;j++)v=mv(v);
if(mv(v).some((x,j)=>v[j]<=0n||x>=2n*v[j]))throw Error("growth certificate");
for(let g=0;g<4;g++){
 let q=0, visited=new Set();
 while(!visited.has(q)){visited.add(q);q=E[q][g];if(q<0)throw Error("constant stream");}
}
~~~

The reduction retains joint gap histories, as opposed to pooling independent per-gap votes. It also keeps the exterior free deliberately: the actual impulse orbit satisfies the strip equations, but the converse is not asserted.