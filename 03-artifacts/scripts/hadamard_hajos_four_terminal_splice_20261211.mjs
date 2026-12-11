import assert from 'node:assert/strict';
const pc=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
const portPairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], mates=[[0,5],[1,4],[2,3]];
function engine(n,local){
 const edges=[],ids=Array.from({length:n},()=>[]);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++){ids[a][b]=ids[b][a]=edges.length;edges.push([a,b]);}
 const groups=Array.from({length:6},()=>[]), pieces=[];
 const bit=(a,b)=>1<<ids[a][b], pos=i=>1n<<BigInt(4*i);
 for(let root=0;root<n;root++)(function rec(v,V,E){
  if(pc(V)>=3&&v>root)pieces.push([E|bit(v,root),0n,1]);
  for(let w=root+1;w<n;w++)if(!(V>>w&1))rec(w,V|(1<<w),E|bit(v,w));
 })(root,1<<root,0);
 if(local){
  for(let i=0;i<6;i++){
   const[a,b]=portPairs[i],others=[0,1,2,3].filter(q=>q!==a&&q!==b);
   (function rec(v,V,E){
    if(v===b){
     const typ=+(Boolean(V&(1<<others[0])))+2*+(Boolean(V&(1<<others[1])));
     pieces.push([E,pos(4*i+typ),0]);if(!typ)groups[i].push([V,E]);return;
    }
    for(let w=0;w<n;w++)if(!(V>>w&1))rec(w,V|(1<<w),E|bit(v,w));
   })(a,1<<a,0);
  }
  for(let i=0;i<3;i++){
   const[a,b]=mates[i];
   for(const [V,E] of groups[a])for(const [W,F] of groups[b])if(!(V&W))pieces.push([E|F,pos(24+i),0]);
  }
 }
 const at=edges.map((_,i)=>pieces.filter(([p])=>p>>i&1));
 const cache=new Map([[0,new Map([[0n,0]])]]);
 function prof(mask){
  if(cache.has(mask))return cache.get(mask);
  const i=31-Math.clz32(mask&-mask),ans=new Map();
  for(const [m,k,c] of at[i])if((m&mask)===m)for(const [j,s] of prof(mask^m)){
   const u=k+j,v=c+s;if(v<(ans.get(u)??Infinity))ans.set(u,v);
  }
  cache.set(mask,ans);return ans;
 }
 const encode=(m,f)=>edges.reduce((s,[a,b],i)=>m>>i&1?s|bit(f(a),f(b)):s,0);
 const decode=u=>Array.from({length:27},(_,i)=>Number((u>>BigInt(4*i))&15n));
 return {edges,ids,prof,encode,decode};
}
function score(a,b){
 let d=0;
 for(let i=0;i<24;i+=4){
  const [z,x,y,w]=a.slice(i,i+4),[Z,X,Y,W]=b.slice(i,i+4),p=z+x+y+w;
  if(p!==Z+X+Y+W||w>Z||x+w>Z+Y||y+w>Z+X||W>z)return Infinity;
  d+=p;
 }
 const k=a[24]+a[25]+a[26];
 if(k!==b[24]+b[25]+b[26])return Infinity;
 for(let i=24;i<27;i++)if(a[i]+b[i]>k)return Infinity;
 return d+k;
}
const A=engine(5,true),G=engine(6,false), P=[];
const map=(m,f)=>A.edges.reduce((s,[a,b],i)=>m>>i&1?s|(1<<G.ids[f(a)][f(b)]):s,0);
for(let m=0;m<1<<10;m++){
 let deg=0;for(let i=0;i<10;i++)if(m>>i&1){const [a,b]=A.edges[i];deg^=(1<<a)|(1<<b);}
 if(!(deg&16))P.push({deg,x:map(m,i=>i),y:map(m,i=>i===4?5:i),profiles:[...A.prof(m)].map(([k,s])=>[A.decode(k),s])});
}
let checks=0;
for(const a of P)for(const b of P)if(a.deg===b.deg&&!(a.x&b.y)){
 let v=Infinity;for(const [k,s] of a.profiles)for(const [l,t] of b.profiles)v=Math.min(v,s+t+score(k,l));
 assert.equal(v,G.prof(a.x|b.y).get(0n));checks++;
}
const a=(1<<A.ids[0][4])|(1<<A.ids[1][4])|(1<<A.ids[2][4])|(1<<A.ids[3][4]);
const b=(1<<A.ids[1][2])|(1<<A.ids[0][3]);
assert.equal(G.prof(map(a,i=>i)|map(b,i=>i===4?5:i)).get(0n),2);
assert.equal([...A.prof(a).keys()].some(z=>Number(z>>96n)),false);
console.log({checks,sharedPrivateVertex:2});