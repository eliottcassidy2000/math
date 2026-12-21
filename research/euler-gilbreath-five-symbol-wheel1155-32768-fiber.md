# Modulo 11 stops the five-symbol clock, but leaves a sharp 32,768-word fiber

The [27-gap clock on wheel 105](https://github.com/eliottcassidy2000/math/blob/b910f9f2e7ba84f17f029bcac865665f9d2da6dc/research/gilbreath-five-symbol-wheel105-sharp-first-row-clock-27.md) cannot survive a new guard at 11: every block variant fills all residues mod 11. More strongly, on wheel 1155 **no packet of 268 half-gaps in {1,2,3,4,5} exists**. The maximum length is 267. The maximum fiber of words having a common fixed start, first gap, first difference row, last gap, and total span, *over all lengths*, is **32,768**. It is attained at length 166, start residue 533, first and last gaps 4, span 622. The maximum concerns the same-first-row model, not the coarser full-apex-only observation.

The valid residue digraph is a DAG. For fiber counts use the state (residue before current gap, current gap); the transition label is the next first-row difference. Fixing the first gap and start means each path is one raw word with that first row. Carry one nonnegative count vector per observed difference word and initial state. For an upper bound, forget exact span; keep endpoint residue and last gap. The theorem concerns a **marked last gap**; it does not assert that the same upper bound holds when different last gaps may be combined. Pareto-pruning count vectors is exact for the enlarged problem because future transitions are positive linear maps. The count cap 32,768 holds with the marked last gap. The attaining label string has all 32,768 accepted paths at a single exact span, so both relaxations concerning the span agree at this example. All paths are wheel-admissible, not claimed consecutive-prime packets.

## Replay

```js
const Q=1155,ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:Q},(_,i)=>i).filter(ok);
let D=new Int16Array(Q);
for(let i=1;i<=268;i++){
 const F=D.slice();
 for(let x of V)for(let g=1;g<=5;g++){let y=(x+2*g)%Q;if(ok(y))F[x]=Math.max(F[x],1+D[y]);}
 if(i===268&&(!F.every((x,j)=>x===D[j])||Math.max(...F)!==267))throw Error("length");
 D=F;
}
const E=V.flatMap(v=>[1,2,3,4,5].map(g=>[v,g]).filter(([v,g])=>ok((v+2*g)%Q)));
const M=new Map(E.map(([v,g],i)=>[v*8+g,i]));
const B=E.map(([v,g])=>[1,2,3,4,5].map(h=>[Math.abs(h-g),M.get(((v+2*g)%Q)*8+h),h]).filter(([,j])=>j!==undefined));
function reduce(M){
 const A=[...M.values()].sort((a,b)=>b.total-a.total),C=[];
 for(let v of A)if(!C.some(u=>u.total>=v.total&&[...v.map].every(([i,x])=>(u.map.get(i)||0)>=x)))C.push(v);
 return C;
}
let A=E.map((_,i)=>({map:new Map([[i,1]]),total:1})),best=1;
for(let n=2;A.length&&n<=268;n++){
 const R=new Map();
 for(let {map} of A)for(let c=0;c<=4;c++){
  const m=new Map();let total=0;
  for(let [i,x] of map)for(let [d,j] of B[i])if(c===d){m.set(j,(m.get(j)||0)+x);total+=x;}
  if(total)R.set([...m].sort((a,b)=>a[0]-b[0]).join(";"),{map:m,total});
 }
 A=reduce(R);for(let {map} of A)for(let x of map.values())best=Math.max(best,x);
}
if(best!==32768||A.length)throw Error("upper");
const w="112111211114444211211121112111211144441144441144111211121122011211114411112212211121120112211114411112110221121112111441221444411441112111211121112112444411112111211";
let H=new Map([[M.get(533*8+4)+",4",1]]);
for(let c of w){
 const J=new Map();
 for(let [k,x] of H){const [i,s]=k.split(",").map(Number);for(let [d,j,h] of B[i])if(d===+c){
  const z=j+","+(s+h);J.set(z,(J.get(z)||0)+x);
 }}
 H=J;
}
if(w.length!==165||H.get(M.get(614*8+4)+",622")!==32768)throw Error("lower");
```
