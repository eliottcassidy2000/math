{

const n=14, E=Array.from({length:n},()=>new Set());const add=(i,j)=>{E[i].add(j);E[j].add(i);};
for(let i=0;i<7;i++){add(i,(i+1)%7);add(i,i+7);add((i+3)%7,i+7);}
const R=E.map((a,i)=>new Set(E.flatMap((b,j)=>i!==j&&!a.has(j)&&![...a].some(u=>b.has(u))?[j]:[])));
const pairs={};for(let i=0;i<n;i++)for(const j of R[i])if(j>i){const k=[i>=7,j>=7].join(',');pairs[k]=(pairs[k]??0)+1;}
const cs={};let triangles=[];
for(let i=1;i<1<<n;i++){
 const W=Array.from({length:n},(_,j)=>j).filter(j=>i>>j&1);
 if(W.every((a,k)=>W.slice(k+1).every(b=>R[a].has(b)))){
  const key=W.map(x=>x<7?'v':'c').sort().join('');cs[key]=(cs[key]??0)+1;
  if(W.length>=3)triangles.push(W);
 }
}
if(pairs['false,true']!==7||pairs['true,true']!==14||cs.ccc!==7||triangles.length!==7)throw Error('dictionary');
console.log({pairs,cs,triangles,resRow:E.map((_,i)=>[...R[i]])});

}
{

const range=n=>Array.from({length:n},(_,i)=>i);
function hosi(){
 const G=range(50).map(()=>new Set());const add=(a,b)=>{G[a].add(b);G[b].add(a);};
 for(let i=0;i<5;i++)for(let x=0;x<5;x++){
  add(5*i+x,5*i+(x+1)%5);add(25+5*i+x,25+5*i+(x+2)%5);
  for(let j=0;j<5;j++)add(5*i+x,25+5*j+(x+i*j)%5);
 }return G;
}
const G=hosi();for(const [i,a] of G.entries()){if(a.size!==7)throw Error("degree");for(let j=i+1;j<50;j++)if([...a].filter(k=>G[j].has(k)).length!==Number(!a.has(j)))throw Error("Moore");}
let census={},total=0;
function audit(V){
 const A=range(7).map(i=>[...G[V[i]]].find(x=>G[V[(i+3)%7]].has(x)));
 const H=new Set([...V,...A]);if(H.size!==14)throw Error("core");
 const outside=range(50).filter(x=>!H.has(x)); const touch=outside.map(x=>[...G[x]].filter(v=>H.has(v)));
 const r=touch.filter(T=>T.length===3).length;
 const counts=range(4).map(j=>touch.filter(a=>a.length===j).length);
 if(counts.join()!==[1-r,14+3*r,21-3*r,r].join())throw Error("counts");
 if(r)throw Error('unexpected Hoffman–Singleton triple contact');
 const z=outside[touch.findIndex(a=>!a.length)];
 const pend=outside.filter((x,i)=>touch[i].length===2&&touch[i].some(v=>V.includes(v)));
 if(pend.length!==7||!pend.every(v=>G[z].has(v)))throw Error("unique far");
 census[r]=(census[r]??0)+1;total++;
}
for(let start=0;start<50;start++){
 function scan(path){
  const last=path.at(-1);
  if(path.length===7){if(last>path[1]&&G[last].has(start))audit(path);return;}
  for(const x of G[last])if(x>start&&!path.includes(x))scan([...path,x]);
 }
 scan([start]);
}
if(total!==18000||census[0]!==18000)throw Error('census');
console.log({total,census});
function cycles(d,p,m,u,v,r){
 const D=BigInt(d),N=BigInt(d-1);
 const f=x=>{x=BigInt(x);let a=2n,b=x;for(let i=2;i<=r;i++)[a,b]=[b,x*b-N*a];return b;};
 return (f(D)+BigInt(p)*f(u)+BigInt(m)*f(v))/BigInt(2*r);
}
const h57=cycles(57,1729,1520,7,-8,7);if(h57!==123243120000n)throw Error('conditional count');console.log({moore57Heptagons:String(h57)});

}
