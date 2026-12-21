# A shared endpoint fault costs exactly five adaptive reads

For the [five-way Gilbreath wheel register with one shared physical fault](https://github.com/eliottcassidy2000/math/blob/13167e213d13dccff9a1fd3bbe1237a010c9937f/research/hadamard-gilbreath-five-way-shared-endpoint-fault-budget.md), the exact fixed-bank minimum is seven. The adaptive minimum is **five**. A fault changes either one cumulative offset consistently in every incident secant, or one independently measured direct gap. No coordinate rereads are needed.

## Lower bound on the full query menu

Restrict the adversary to the four product paths. Their cumulative offset tables differ only at P_1 and P_7, with independent binary choices x and y at those endpoints. The direct gap pairs (g_1,g_2) and (g_7,g_8) are respectively two normalized copies of x,y. Ignore all other direct-gap faults, and allow the adversary only the following seven scenarios for each product path: no fault, or a flip of one of the four normalized direct copies or one of the two variable endpoint bits. Each is a valid physical fault.

Every query in the full menu is now either constant, one of the four direct copies, one of the two possibly flipped endpoint bits, or the chord between them. The chord, after offset and rescaling, gives their signed difference. In particular, overlapping secants with the same single variable endpoint do not yield a new bit. On these 28 labeled scenarios, the decision recursion below checks that **four reports cannot recover the two true bits**, even allowing free selection among the seven normalized query types. The true bypass was not needed in the obstruction.

## Upper bound with independent measurements

Use only the seven physical slots of Hadamard's fixed bank: g_1,g_2,g_7,g_8 and the secants (1,7),(0,3),(4,13). The last three have disjoint endpoint sets, and the direct gaps are measured independently. Thus a physical fault can corrupt at most one of the seven report values. Their equality masks on the five words are given below. The one-wrong-report recursion finds a five-step decision tree in this bank, including a branch for out-of-alphabet answers. It never rereads. One can reconstruct a tree by taking the first affordable query in the recursion at each step.

The result concerns the wheel register and the stated measurement model, not prime adjacency or arbitrary correlated faults.

## Standalone replay

~~~js
const W=["3534351513212","3534353313212","5312313353432","5334351513212","5334353313212"];
const P=W.map(w=>{let p=[0];for(const c of w)p.push(p.at(-1)+Number(c));return p;});
const prod=[0,1,3,4].map(i=>P[i]);
if(prod[0].some((v,i)=>i!==1&&i!==7&&prod.some(p=>p[i]!==v)))throw Error("product offsets");
if(JSON.stringify(prod.map(p=>[p[1],p[7]]))!=="[[3,24],[3,26],[5,24],[5,26]]")throw Error("product bits");
const scenarios=[];
for(let x=0;x<=1;x++)for(let y=0;y<=1;y++){
 const v=[x,x,y,y,x,y];
 for(let j=-1;j<6;j++){
  const a=v.map((q,i)=>q^(i===j));a.push(a[4]-a[5]);
  scenarios.push([2*x+y,a]);
 }
}
const memo=new Map;
function lower(s,h){
 if(s.every(j=>scenarios[j][0]===scenarios[s[0]][0]))return true;
 if(!h)return false;
 const k=s.join()+":"+h;if(memo.has(k))return memo.get(k);
 for(let i=0;i<7;i++){
  let B=new Map;
  for(const j of s){
   const q=scenarios[j][1][i];if(!B.has(q))B.set(q,[]);B.get(q).push(j);
  }
  if(B.size>1&&[...B.values()].every(t=>lower(t,h-1))){memo.set(k,true);return true;}
 }
 memo.set(k,false);return false;
}
if(lower(scenarios.map((_,i)=>i),4))throw Error("lower bound");
const slots=[[0,1],[1,2],[6,7],[7,8],[1,7],[0,3],[4,13]];
const R=slots.map(([i,j])=>{
 const c=P.map(p=>p[j]-p[i]);
 return [...new Set(c)].map(v=>c.reduce((m,x,k)=>m|((x===v)<<k),0));
});
const D=new Map;
function upper(z,o,u,h){
 const s=z|o;if(!(s&(s-1)))return true;if(!h)return false;
 const k=[z,o,u,h].join();if(D.has(k))return D.get(k);
 for(let j=0;j<R.length;j++)if(u>>j&1){
  if([...R[j],0].every(m=>upper(z&m,(z&~m)|(o&m),u^(1<<j),h-1))){D.set(k,true);return true;}
 }
 D.set(k,false);return false;
}
if(!upper(31,0,127,5))throw Error("upper bound");
~~~
