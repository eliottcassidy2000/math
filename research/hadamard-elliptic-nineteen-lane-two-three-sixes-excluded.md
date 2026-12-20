# No 19-lane three-erasure bank has exactly two or three weight-six rows

Starting from the [even-projection reduction](https://github.com/eliottcassidy2000/math/blob/de22cedc8b02b61219240932eda841f527cb7a19/research/erdos-elliptic-three-erasure-nineteen-lane-even-projection.md), both tight incidence cases can be exhausted by small triangle-decomposition searches. These exclusions leave 19 versus 20 open.

In a putative bank, all nine row weights are 5 or 6. Any mixed pair meets once; two weight-six rows meet in zero or two columns, and two weight-five rows meet at most once. For b=2 or 3 weight-six rows, total incidences are 45+b. Convexity on 19 columns gives at least 33+2b pair incidences; the row-pair bound is 36+binomial(b,2), equal to that lower bound at both values. Thus columns must all be pairs or triples, every row pair involving a weight-five row meets exactly once, and every pair of weight-six rows meets twice.

* **Two weight-six rows.** There are ten pair columns and nine triple columns. A weight-five row lies in two pairs and three triples; a weight-six row lies in three pairs and three triples. The pair-column graph is simple, with exactly two degree-three vertices (the weight-six names) and seven degree-two vertices. Suppressing degree-two vertices in the special component yields either three parallel paths (theta) or a connecting path with one loop at each end (dumbbell); all other components are simple cycles. The replay generates all 20 possibilities up to relabeling, with their necessary simple-graph path-length restrictions. The remaining pair capacities have exactly 46 triangular fillings across these fixed representatives. None passes the named projection tests.
* **Three weight-six rows.** There are nine pairs and ten triples; every pair-graph vertex has degree two. The possible cycle partitions are 9, 6+3, 5+4, 3+3+3. On fixed representatives, try all choices of the three weight-six names. The respective numbers of triangle fillings are 255, 552, 80, and 954. Again none passes the named tests; these are labeled counts on fixed representatives, not counts up to global symmetry.

For a fixed pair graph, initialize the target pair multiplicities to one, or two between weight-six names, and subtract the pair edges. Decompose the remainder by repeatedly selecting its first remaining edge and trying every containing triangle with positive remaining capacity. No triangle can recur because trace lanes are distinct columns. If an edge still has multiplicity after a triangle is appended, force increasing triangle indices until that edge is exhausted; this discards only duplicate orderings. At each leaf, for each CM row, test all nonzero combinations of the other eight rows on that row's complement. Any weight below four is a valid exclusion.

With the independently excluded all-six case, the only remaining weight-six counts are **0, 1, 4, 5, 6, 7, 8**. These are cases in an infinite-trace identifiability problem, not ranks of individual elliptic curves.

## Exact replay (Node)

~~~js
{
function run(){
const E=Array.from({length:9},()=>Array(9).fill(-1)),ends=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)E[i][j]=E[j][i]=ends.push([i,j])-1;
const triples=[],by=ends.map(()=>[]);
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
 const t={v:[i,j,k],e:[E[i][j],E[i][k],E[j][k]],id:triples.length};triples.push(t);for(const x of t.e)by[x].push(t);
}
function cycles(n,lo=3){if(!n)return [[]];const out=[];for(let a=lo;a<=n;a++)for(const b of cycles(n-a,a))out.push([a,...b]);return out;}
const hosts=[];
for(let a=1;a<=8;a++)for(let b=Math.max(a,2);b<=8;b++)for(let c=b;c<=8;c++)
 for(const C of cycles(10-a-b-c))hosts.push(["theta",[a,b,c],C]);
for(let a=3;a<=8;a++)for(let b=a;b<=8;b++)for(let c=1;c<=8;c++)
 for(const C of cycles(10-a-b-c))hosts.push(["dumbbell",[a,b,c],C]);
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const out=[];
for(const [kind,V,C] of hosts){
 const leave=[];let v=2;
 function path(a,b,k){let x=a;for(let i=1;i<k;i++){leave.push([x,v]);x=v++;}leave.push([x,b]);}
 if(kind==="theta")for(const k of V)path(0,1,k);
 else {path(0,0,V[0]);path(1,1,V[1]);path(0,1,V[2]);}
 for(const k of C){const x=v++;path(x,x,k);}
 if(v!==9||leave.length!==10||new Set(leave.map(([x,y])=>E[x][y])).size!==10)throw Error("host");
 const cnt=ends.map(([x,y])=>1+Number(x===0&&y===1));for(const [x,y] of leave)cnt[E[x][y]]--;
 const rows=new Int32Array(9);leave.forEach(([x,y],i)=>{rows[x]|=1<<i;rows[y]|=1<<i;});
 const hist={},used=new Uint8Array(84),P=[];let nodes=0,total=0,min4=0;
 function go(prev=-1,choice=-1){nodes++;const e=cnt.findIndex(x=>x>0);
  if(e<0){total++;let n=20;
   for(let i=0;i<9&&n>=4;i++)for(let m=1;m<512;m++)if(!(m>>i&1)){let x=0;for(let j=0;j<9;j++)if(m>>j&1)x^=rows[j];n=Math.min(n,pc(x&~rows[i]));if(n<4)break;}
   hist[n]=(hist[n]??0)+1;if(n>=4)min4++;return;
  }
  for(const t of by[e])if(!used[t.id]&&(e!==prev||t.id>choice)&&t.e.every(k=>cnt[k])){
   for(const k of t.e)cnt[k]--;used[t.id]=1;
   const bit=1<<(10+P.length);P.push(t.id);for(const x of t.v)rows[x]|=bit;
   go(e,t.id);
   for(const x of t.v)rows[x]^=bit;P.pop();used[t.id]=0;for(const k of t.e)cnt[k]++;
  }
 }go();out.push({kind,V,C,nodes,total,hist,min4});
}
return out;
}
const out=run();
if(out.length!==20||out.reduce((a,b)=>a+b.total,0)!==46||out.some(x=>x.min4))throw Error(JSON.stringify(out));
console.log(out);
}
{
function run(){
const E=Array.from({length:9},()=>Array(9).fill(-1)),ends=[];
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)E[i][j]=E[j][i]=ends.push([i,j])-1;
const triples=[], by=ends.map(()=>[]);
for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
 const e=[E[i][j],E[i][k],E[j][k]], t={v:[i,j,k],e,id:triples.length};triples.push(t);for(const x of e)by[x].push(t);
}
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const out=[];
for(const type of [[9],[6,3],[5,4],[3,3,3]]){
 const leave=[];let s=0;
 for(const len of type){for(let i=0;i<len;i++)leave.push([s+i,s+(i+1)%len]);s+=len;}
 // The endpoint formula above already includes the block shift exactly once.
 const hist={};let count=0,nodes=0,witness=null;
 for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++){
  const bs=(1<<a)|(1<<b)|(1<<c), cnt=ends.map(([x,y])=>1+Number(Boolean((bs>>x&1)&&(bs>>y&1))));
  for(const [x,y] of leave)cnt[E[x][y]]--;
  const path=[],used=new Uint8Array(84), rows=new Int32Array(9);
  leave.forEach(([x,y],i)=>{rows[x]|=1<<i;rows[y]|=1<<i;});
  function go(lastEdge=-1,lastChoice=-1){nodes++;
   let e=cnt.findIndex(n=>n>0);
   if(e<0){
    count++;let mn=20;for(let i=0;i<9&&mn>=4;i++)for(let m=1;m<512;m++)if(!(m>>i&1)){
     let x=0;for(let j=0;j<9;j++)if(m>>j&1)x^=rows[j];mn=Math.min(mn,pc(x&~rows[i]));if(mn<4)break;
    }
    hist[mn]=(hist[mn]??0)+1;if(mn>=4)witness={a,b,c,leave,path:path.map(t=>t.v)};
    return;
   }
   for(const t of by[e]){if(used[t.id]||(e===lastEdge&&t.id<=lastChoice)||!t.e.every(k=>cnt[k]))continue;
    for(const k of t.e)cnt[k]--;used[t.id]=1;
    const bit=1<<(9+path.length);for(const v of t.v)rows[v]|=bit;path.push(t);
    go(e,t.id);
    path.pop();for(const v of t.v)rows[v]^=bit;used[t.id]=0;for(const k of t.e)cnt[k]++;
   }
  }go();
 }
 out.push({type,count,nodes,hist,witness});
}
return out;
}
const out=run();
if(String(out.map(x=>x.count))!=="255,552,80,954"||out.some(x=>x.witness))throw Error(JSON.stringify(out));
console.log(out);
}
~~~
