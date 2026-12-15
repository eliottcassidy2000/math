'use strict';
const P=[[3,4,8,26],[7,10,19,20],[1,16,22],[1,6,7,26],[3,6,8,23],[8,10,21],[5,10,13,26],[1,6,18,23],[7,9,15,17],[8,13,16,20],[9,12,15],[19,23,24],[0,13,18,24],[5,12,22],[0,12,24],[4,17,18],[2,5,11,22],[4,13,17,21],[0,11,19],[2,14,16,18],[20,21,25],[9,12,15],[2,5,14,24],[6,17,25],[2,3,4,11],[3,14,22],[0,11,23,25]],R=[0,1,4,5,8,9,14,19,25],G=[[12,14,18],[2,3,7],[15,17,24,0],[6,13,16,22],[4,5,9],[8,10,21],[19,25],[1,11],[20,23,26]],T=[[[[[0,2],[0,4],[1,3],[1,5],[2,4],[2,5],[3,4],[3,5]],[[0,4],[1,3],[2,5]]]],[[[[0,2],[0,3],[1,4],[1,6],[2,4],[2,5],[3,6],[3,7],[4,7],[5,6],[5,7]],[[0,3],[1,6],[2,4],[5,7]]],[[[0,2],[0,3],[1,4],[1,6],[2,4],[2,7],[3,5],[3,6],[4,7],[5,6],[5,7]],[[0,3],[1,6],[2,4],[5,7]]]]];
let count=0, covers=0;const N=27,full=(1<<N)-1;
const M=Array.from({length:N},(_,j)=>P.reduce((s,r,i)=>s|(r.includes(j)?1<<i:0),0));
function f(i,k,z){if(!k){count++;if(z===full)covers++;return;}for(let j=i;j+k<=N;j++)f(j+1,k-1,z|M[j]);}
f(0,8,0);if(covers||count!==2220075)throw Error("cover count");
function valid(n,E){for(let k=1;k<3**n;k++){let x=[],r=k;for(let i=0;i<n;i++){x.push(r%3);r=Math.floor(r/3);}
 const w=E.reduce((t,[a,b])=>t+(+(!!((x[a]+x[b])%3))),0);if(w<2||w<3&&!x[0]&&!x[1])throw Error("port distance");}}
for(let i=0;i<T.length;i++)for(const [E] of T[i])valid(6+2*i,E);
const S=[],B=[];
if(String(G.flat().sort((a,b)=>a-b))!==String(P.map((_,i)=>i)))throw Error("left assignment");
for(let k=0;k<R.length;k++){
 const g=G[k], r=R[k], odd=g.find(i=>P[i].length===4);
 if(odd===undefined||g.length<2||g.some(i=>!P[i].includes(r)))throw Error("right assignment");
 for(const j of g){
  const q=[r,...P[j].filter(v=>v!==r)],p=i=>[j,q[i>>1],i&1].join(":");
  const [E,D]=T[q.length-3][+(j===odd)];
  for(const [a,b] of E){if((a>>1)===(b>>1))throw Error("same meeting");B.push([p(a),p(b)]);if(!D.some(([u,v])=>u===a&&v===b))S.push([p(a),p(b)]);}
 }
 for(let i=0;i<g.length;i++){const e=[[g[i],r,0].join(":"),[g[(i+1)%g.length],r,1].join(":")];S.push(e);B.push(e);}
}
function adj(E){const Z=new Map;for(const [i,j] of E){if(!Z.has(i))Z.set(i,[]);if(!Z.has(j))Z.set(j,[]);Z.get(i).push(j);Z.get(j).push(i);}return Z;}
const A=adj(S),D=adj(B),stack=new Set,cycles=[];
for(const p of A.keys())if(!stack.has(p)){const q=[p];stack.add(p);for(let i=0;i<q.length;i++)for(const j of A.get(q[i]))if(!stack.has(j)){stack.add(j);q.push(j);}if(q.length%2!==1)throw Error("even cycle");cycles.push(q.length);}
const C=E=>E.filter(([p,q])=>p.split(":")[0]!==q.split(":")[0]);
if(S.length!==192||B.length!==288||A.size!==192||D.size!==192||[...A.values()].some(x=>x.length!==2)||[...D.values()].some(x=>x.length!==3)||C(S).length!==27||String(C(S))!==String(C(B)))throw Error("degrees / nested ports");
console.log(JSON.stringify({count,covers,right:R,oneErasure:S.length,oneLie:B.length,rightLinks:C(B).length,cycles}));
