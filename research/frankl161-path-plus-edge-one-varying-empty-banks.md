# Frankl 161: the one-varying path-plus-edge lift cannot have two empty banks

In the stabilized split-witness \(P_3+K_2\) chart, suppose exactly one other tight mark \(y\) is constant on the \(x\)-edge bases, the other mark \(z\) varies, and each basis family has a single inactive trace. This branch is impossible. It complements [Nemenyi's both-constant exclusion with two empty banks](https://github.com/eliottcassidy2000/math/commit/d8a5c79f79b40adf809a601a655479b9746a0dc5). The argument does not exclude multiple inactive traces or prove a new universal bound.

### Physical filter before counting lifted masks

A single inactive trace is empty, by the empty intersection away from the tight mark. The stabilized no-triple condition makes each basis have at least three remaining bits after its own mark is removed. By [the tagged lift rules](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155), the constant \(y\)-basis masks have no witness and the varying \(z\)-bases omit \(y\) and carry at most one witness each. The two families are individually antichains with empty intersection in the seven-bit active/witness ground. The full projection and global absorber constraints can only restrict them further.

Use [the upper-ideal test](https://github.com/eliottcassidy2000/math/commit/0865c99b26e7c1388a039e47a1118b38a950b1fc) on the union of *all* \(z\)-bases. This is a physical \(x\)-free row missing \(y\). If it carries even one witness and contains a whole active edge \(e\), the forced \(e+w\) packet puts it in the upper ideal \(H\), hence in \(H\cap L=P_x\). But every member of \(P_x\) contains \(y\). Thus all the active bits used in the \(z\)-family together must form an independent set whenever any tag appears. This union condition is inherited by subfamilies.

### Budget and finite certificate

For edge masks \(3,5,24\), there are seven nonempty edge unions. The shell, four witness-free complete edges, and the \(00\) packets cost \(n+4+21=n+25\) rows. For \(n\ge15\), the other three tight traces \(10,01,11\) can use at most 40 rows in total. No outputs in those three traces meet the shell: inactive ground size is at least five and every trace here has its inactive bank empty. Within any one trace, a mask \(b\) contributes all \(S\lor b\lor w\), for nonempty edge union \(S\) and witness addition \(w\) in \(\{u,v,uv\}\). The double trace uses all \(b_y\lor b_z\).

The [tagged lower bound](https://github.com/eliottcassidy2000/math/commit/3e370db856af93c507cc5a577e65201085f3f155) charges at least eleven in each singleton trace. The [untagged join bound](https://github.com/eliottcassidy2000/math/commit/d8a5c79f79b40adf809a601a655479b9746a0dc5) charges at least five in the double trace: its untagged adjoined masks have empty intersection, by independent choices from both families. Consequently any potential family of total cost at most 40 has each singleton cost at most 24.

To search, choose a basis omitting the first outstanding bit until all seven omissions are covered. Every complete basis family contains a subfamily built this way; the packet counts are monotone on subfamilies and the union/independence constraint persists. The replay obtains 173 constant and 209 varying certificates under the singleton cap. Of the 2,793 compatible pairs tested within the combined singleton cap, none has total cost at most 40. The smallest total in the searched list is 45; with a witness present in the varying subfamily it is 50. These are facts about the finite screened list, not counts of actual Frankl families.

Three useful pieces stay separate: the physical ideal filter, the earlier shell ledger, and the two-family charged join test. The one-varying case with several inactive traces remains.

```js
const E=[3,5,24],L=[3,5,7,24,27,29,31],U=127,W=96;
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const pop=x=>{let n=0;for(;x;x&=x-1n)n++;return n};
const bit=x=>1n<<BigInt(x), under=(x,y)=>(x&y)===x;
const pt=b=>L.reduce((v,s)=>v|bit(s|b|32)|bit(s|b|64)|bit(s|b|96),0n);
const opts=Array.from({length:128},(_,x)=>x).filter(x=>pc(x)>=3&&(x&W)!==W);
function enumB(mark) {
 const G=new Map,visited=new Set;
 function rec(om,v,as,un) {
  if(pop(v)>24)return;
  if(mark===1&&un&W&&E.some(e=>(un&e)===e))return;
  const id=as.reduce((s,x)=>s|bit(x),0n);if(visited.has(id))return;visited.add(id);
  if(om===U){G.set(id,{as,v,c:pop(v),un});return;}
  const b=(U^om)&-(U^om);
  for(const x of opts)if((mark||!(x&W))&&!(x&b)&&!as.some(y=>under(x,y)||under(y,x)))rec(om|(U^x),v|pt(x),[...as,x],un|x);
 }
 rec(0,0n,[],0);
 return [...G.values()];
}
const A=enumB(0),B=enumB(1);let best=99,audits=0;
let unionBest=99, tagged=0, tight=[];
for(const y of A)for(const z of B){
 if(y.c+z.c>40)continue;
 const M=y.as.reduce((v,a)=>z.as.reduce((v,b)=>v|pt(a|b),v),0n),c=y.c+z.c+pop(M);
 audits++;best=Math.min(best,c); if(z.un&W){tagged++;unionBest=Math.min(unionBest,c);}
 if(c<=40)tight.push({y:y.as,z:z.as,c});
}
const out=[A.length,B.length,best,tagged,unionBest,audits,tight.length];
if(out.join()!=='173,209,45,252,50,2793,0')throw Error(out);
console.log(out);
```
