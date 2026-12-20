# Nineteen lanes: two or three weight-six CM rows are impossible

The [global three-erasure bracket is 19–20](https://github.com/eliottcassidy2000/math/blob/08466a9782c504cd090484ca8f5175e06179e9f0/research/gauss-elliptic-three-erasures-nineteen-twenty-bracket.md). At length 19, [Kaczynski's parity test](https://github.com/eliottcassidy2000/math/blob/adfaa5d154f22dae15eb0b473c51a7ea89b78356/research/elliptic-nine-cm-three-erasure-golay-19-20.md) leaves only weight-five and weight-six named rows, and [Erdős's incidence equality](https://github.com/eliottcassidy2000/math/blob/de22cedc8b02b61219240932eda841f527cb7a19/research/erdos-elliptic-three-erasure-nineteen-lane-even-projection.md) constrains the cases with 2 or 3 sixes. Both cases are now excluded by finite exhaustion.

Let a be the number of weight-six rows. For a=2,3 the lower bound on pair incidences from balancing 45+a ones across 19 columns is 33+2a. The upper bound from pairwise overlap is 36+binom(a,2), the same number in these two cases. Thus columns have degree two or three; overlaps are exactly one except for pairs of sixes, which meet twice. In the graph of degree-two columns, an ordinary row has degree two, and a weight-six row has degree 5−a. The degree-three columns must decompose the remaining edge multiset into distinct triangles.

When a=2 label the special rows 0 and 1 and enumerate all simple pair graphs of prescribed degrees, then all triangle completions. When a=3 the pair graph is 2-regular, so fix one labeling of each possible cycle partition and try all 84 choices of the three special vertices. These counts are counts for the stated normalization, **not** counts of unlabeled designs.

| Sixes | Starting graphs or (graph, special set) | Triangle completions | Pass ambient minimum five | Pass named projections |
|---:|---:|---:|---:|---:|
| 2 | 43,197 | 70,560 | 0 | 0 |
| 3 | 336 | 1,841 | 40 | 0 |

The ambient test may require distance five: any word of weight four would have to avoid every named support to have four ones outside each, but all columns occur in some row. The 40 ambient survivors for a=3 each have a named projection of minimum distance two.

Exact replay:
```js
const E=[],ix=Array.from({length:9},()=>new Int8Array(9));
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++){ix[i][j]=ix[j][i]=E.length;E.push((1<<i)|(1<<j));}
const Tr=[],by=E.map(()=>[]);
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
 const L=[ix[i][j],ix[i][k],ix[j][k]];for(const p of L)by[p].push(Tr.length);
 Tr.push([L,(1<<i)|(1<<j)|(1<<k)]);
}
const wt=n=>{let t=0;for(;n;n&=n-1)t++;return t;};
const order=Array.from({length:511},(_,i)=>i+1).sort((a,b)=>Math.min(wt(a),9-wt(a))-Math.min(wt(b),9-wt(b)));
function check(P,A,S){
 const C=P.map(i=>E[i]).concat(A.map(i=>Tr[i][1])),G=Array(9).fill(0),code=[0];
 C.forEach((c,j)=>{for(let i=0;i<9;i++)if(c>>i&1)G[i]|=1<<j;});
 if(C.length!==19||new Set(C).size!==19||G.some((c,i)=>wt(c)!==5+(S>>i&1)))throw Error("incidence");
 for(const g of G)for(const t of code.slice())code.push(t^g);
 for(const u of order)if(wt(code[u])<5)return 0;
 let d=19;for(const u of order)for(let i=0;i<9;i++)if(!(u>>i&1))d=Math.min(d,wt(code[u]&~G[i]));
 return d;
}
function analyze(P,S,stat){
 const d=new Uint8Array(36).fill(1);for(let j=0;j<36;j++)if((E[j]&S)===E[j])d[j]++;
 for(const i of P)d[i]--;
 const used=new Uint8Array(Tr.length),A=[],seen=new Set();
 function go(left){
  if(!left){
   const key=A.slice().sort((a,b)=>a-b).join(",");if(seen.has(key))return;seen.add(key);
   const result=check(P,A,S);stat[result]=(stat[result]??0)+1;return;
  }
  let best=null;
  for(let j=0;j<36;j++)if(d[j]){
   const choices=by[j].filter(i=>!used[i]&&Tr[i][0].every(x=>d[x]));
   if(choices.length<d[j])return;
   if(!best||choices.length<best.length)best=choices;
   if(choices.length===1)break;
  }
  for(const i of best){used[i]=1;A.push(i);for(const p of Tr[i][0])d[p]--;
   go(left-1);for(const p of Tr[i][0])d[p]++;A.pop();used[i]=0;}
 }
 go(19-P.length);
}
const a3={},a2={};let n3=0,n2=0;
for(const cs of [[9],[6,3],[5,4],[3,3,3]]){
 let a=0,P=[];for(const l of cs){for(let k=0;k<l;k++)P.push(ix[a+k][a+(k+1)%l]);a+=l;}
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){analyze(P,(1<<i)|(1<<j)|(1<<k),a3);n3++;}
}
function graphs(u,d,P){
 if(u===9){n2++;analyze(P,3,a2);return;}
 function add(i,k,W){
  if(!k){const e=d.slice();e[u]=0;for(const j of W)e[j]--;
   graphs(u+1,e,P.concat(W.map(j=>ix[u][j])));return;}
  for(let j=i;j<9;j++)if(d[j]>0)add(j+1,k-1,W.concat(j));
 }
 add(u+1,d[u],[]);
}
graphs(0,[3,3,2,2,2,2,2,2,2],[]);
if(n2!==43197||n3!==336||JSON.stringify(a2)!=='{"0":70560}'||JSON.stringify(a3)!=='{"0":1801,"2":40}')throw Error(JSON.stringify({n2,a2,n3,a3}));
console.log({n2,a2,n3,a3});
```
