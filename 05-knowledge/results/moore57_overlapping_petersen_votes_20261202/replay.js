'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
const key=(...a)=>a.join(',');
const edge=(a,b)=>a<b?key(a,b):key(b,a);
const choose=(a,k)=>k===0?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(x=>[v,...x]));
const range=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,p)=>(x%p+p)%p;
function rowsRank(rows){
 const B=new Map();
 for(let r of rows)while(r){const p=r.toString(2).length-1;
   if(!B.has(p)){B.set(p,r);break;}r^=B.get(p);
 }
 return B.size;
}
function graph(n,f){return range(n).map(x=>range(n).filter(y=>x!==y&&f(x,y)));}
const S=choose(range(5),2);
const pet=graph(10,(i,j)=>S[i].every(x=>!S[j].includes(x)));
function hs(i,j){
 const b=Number(i>=25),c=Number(j>=25),x=i%5,y=j%5,s=Math.floor(i%25/5),t=Math.floor(j%25/5);
 if(b===c)return s===t&&[b?2:1,b?3:4].includes(mod(y-x,5));
 if(b)return hs(j,i);return mod(x+s*t,5)===y;
}
function pentagons(A){
 const C=[];
 for(let start=0;start<A.length;start++){
  const s=[start];
  function rec(){
   if(s.length===5){
    if(s[1]<s[4]&&A[s[4]].includes(start))C.push(s.slice());return;
   }
   for(const v of A[s.at(-1)])if(v>start&&!s.includes(v)){s.push(v);rec();s.pop();}
  }
  rec();
 }return C;
}
function test(A,expected){
 const n=A.length,d=A[0].length,C=pentagons(A),wit=new Map(),pc=new Map();
 const wk=(i,j,k)=>key(i,Math.min(j,k),Math.max(j,k));
 const W=new Map();
 for(const [i,c] of C.entries()){
  pc.set(c.slice().sort((a,b)=>a-b).join(','),i);
  for(let j=0;j<5;j++){
   const z=wk(c[j],c[(j+1)%5],c[(j+4)%5]);
   if(!W.has(z))W.set(z,[]);W.get(z).push(i);
  }
 }
 const tally=Array(C.length).fill(0), allRoot=new Map(), exact=new Map();
 for(let v=0;v<n;v++){
  const heads=A[v],owner=new Map(),branches=heads.map(a=>A[a].filter(x=>x!==v));
  branches.forEach((L,i)=>L.forEach(x=>owner.set(x,i)));
  ok(owner.size===d*(d-1),'breadth-two chart');
  const rows=new Map(), linkVotes=new Map(),map=new Map();let xidx=0;
  for(const [x,i] of owner)for(const y of A[x])if(x<y&&owner.has(y)){
   const j=owner.get(y),id=pc.get([v,x,y,heads[i],heads[j]].sort((a,b)=>a-b).join(','));
   ok(id!==undefined,'physical edge to pentagon');
   map.set(edge(x,y),[xidx,id]);xidx++;
   for(const k of [wk(v,heads[i],heads[j]),wk(heads[i],v,x),wk(heads[j],v,y)]){
    rows.set(k,(rows.get(k)??0n)^(1n<<BigInt(id)));linkVotes.set(k,0);
   }
  }
  // Same wedge row at the center and both tips, in the same global coordinates.
  for(const [k,b] of rows){
   const want=W.get(k).reduce((z,i)=>z^(1n<<BigInt(i)),0n);
   ok(b===want,'overlap consistency');allRoot.set(k,(allRoot.get(k)??0)+1);
  }
  const local=rowsRank(rows.values());ok(local===expected[0],'root rank');
  const f=Array(C.length).fill(0);
  for(const T of choose(range(d),3)){
   const V=new Set(T.flatMap(i=>branches[i]));
   while(V.size){
    let x=V.values().next().value;V.delete(x);const Q=[x];
    for(let j=0;j<Q.length;j++)for(const y of A[Q[j]])if(V.delete(y))Q.push(y);
    if(Q.length!==6)continue;
    const P=[v,...T.map(i=>heads[i]),...Q].sort((a,b)=>a-b);
    const k=P.join(',');if(!wit.has(k))wit.set(k,P);
    for(const x of Q)for(const y of A[x])if(x<y&&Q.includes(y))f[map.get(edge(x,y))[1]]++;
   }
  }
  const rootedIds=new Set([...map.values()].map(x=>x[1]));
  let bits=0n;for(const i of rootedIds){
   ok(f[i]===expected[1],'root completion count');
   if(exact.has(i))ok(exact.get(i)===f[i],'same integer at every root');
   exact.set(i,f[i]);if(f[i]&1)bits^=1n<<BigInt(i);
  }
  for(const a of rows.values()){
   let z=a&bits,s=0;for(;z;z&=z-1n)s^=1;
   ok(!s,'root parity');
  }
 }
 const Wrows=[...W.values()].map(a=>a.reduce((r,i)=>r^(1n<<BigInt(i)),0n));
 ok([...allRoot.values()].every(x=>x===3)&&allRoot.size===W.size,'three views of each wedge');
 const Pcols=[...wit.values()].map(q=>{
  let p=0n;
  for(let i=0;i<C.length;i++)if(C[i].every(x=>q.includes(x))){tally[i]++;p^=1n<<BigInt(i);}
  return p;
 });
 ok(tally.every((f,i)=>f===exact.get(i)),'independent global integer completion tally');
 const wr=rowsRank(Wrows),pr=rowsRank(Pcols);
 const out=[n,C.length,W.size,wr,wit.size,pr,C.length-wr-pr];
 console.log(out.join(', '));return out;
}

ok(test(pet,[5,1]).join(',')==='10,12,30,11,1,1,0','Petersen all-root ranks');
ok(test(graph(50,hs),[56,5]).join(',')==='50,1260,1050,819,525,441,0','HS all-root ranks');
// Wedge-local route table (56 slots, 55 colors), not a full Moore chart.
function factor(n){
 return range(n-1).map(c=>{
  const a=range(n);a[n-1]=c;a[c]=n-1;
  for(let x=0;x<n-1;x++)if(x!==c)a[x]=mod(2*c-x,n-1);
  return a;
 });
}
function local(decom){
 const n=decom[0].length, f=Array(n).fill(0),D=Array.from({length:n},()=>new Set());
 for(let x=0;x<n;x++){
  ok(new Set(decom.map(s=>s[x])).size===n-1&&decom.every(s=>s[x]!==x),'Latin row');
  for(const s of decom){const y=s[x];if(s[y]===x)f[x]++;else D[x].add(y);}
 }
 for(let x=0;x<n;x++)for(const y of D[x])ok(D[y].has(x),'deficit graph symmetry');
 return {f,D};
}
const L=[];
for(let c=0;c<3;c++)L.push(range(56).map(x=>4*Math.floor(x/4)+((x%4)^(c+1))));
for(const f of factor(14))for(let c=0;c<4;c++)L.push(range(56).map(x=>{
 const i=Math.floor(x/4);return 4*f[i]+mod((x%4)+(i<f[i]?c:-c),4);
}));
ok(local(L).f.every(x=>x===55),'complete reciprocity model');
for(let r=1;r<=14;r++){
 const A=L.map(x=>x.slice());
 for(let g=0;g<r;g++){
  const slots=[0,1,3,2].map(x=>x+4*g);
  for(let j=0;j<4;j++){A[0][slots[j]]=slots[(j+1)%4];A[1][slots[j]]=slots[(j+3)%4];}
 }
 const got=local(A);
 ok(got.f.every((v,x)=>v===(x<4*r?53:55)),'local coexistence 53 and 55');
}
const count=57*56*3250/2,E=57*3250/2;
ok(count===5187000&&count-E+1===5094376&&58094400-(count-E+1)===53000024,'global dimensional bound');
console.log('Four-cycle trade certificates at all fourteen packet counts.');


function archived(s){
 const d=57,w=56,T=Array.from({length:d},()=>Array(d).fill(0));
 const a=s.trim().split(/\s+/).map(Number);ok(a.length===1596,'archived triangle size');
 let at=0;for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){T[i][j]=a[at++];T[j][i]=mod(-T[i][j],w);}
 const vote=Array.from({length:d},()=>Array(d).fill(0));
 let triangles=0,six=0;
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)for(let k=j+1;k<d;k++){
  const x=mod(T[i][j]+T[j][k]+T[k][i],w);
  if(!x)triangles+=w;
  if(x===28){six+=28;vote[i][j]++;vote[i][k]++;vote[j][k]++;}
 }
 let pairs=0,badRoutes=0, odd=0,hist={};
 for(let i=0;i<d;i++){
  let leaf=0;
  for(let j=0;j<d;j++)if(i!==j)leaf^=vote[Math.min(i,j)][Math.max(i,j)]&1;
  ok(leaf===0,'all leaf checks pass');
  for(let j=i+1;j<d;j++){
   const x=vote[i][j];hist[x]=(hist[x]??0)+56;odd+=56*(x&1);ok((56*x)%2===0,'interface check');
   const H=Array(w).fill(0);H[T[i][j]]++;
   for(let k=0;k<d;k++)if(k!==i&&k!==j)H[mod(T[i][k]+T[k][j],w)]++;
   for(const h of H){pairs+=56*h*(h-1)/2;if(h!==1)badRoutes+=56;}
  }
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 let g=56;for(let i=1;i<d;i++)for(let j=i+1;j<d;j++)g=gcd(g,mod(T[0][i]+T[i][j]+T[j][0],w));
 ok(g===1&&triangles===0&&pairs/2===778680,'archive fixture closure and full cyclic transport');
 const out={six,odd,hist,badRoutes,squares:pairs/2};console.log(JSON.stringify(out));return out;
}
if(typeof require==='function'&&typeof __dirname==='string'){
 const fs=require('node:fs');
 archived(fs.readFileSync(__dirname+'/../moore_square_trades_20261129/shifts_778680.txt','utf8'));
}
