// Global minimum-width checksum degree and arbitrary-distance raw-tap certificates.
const P=[];
for(let p=2;p<=1100;p++) if(!P.some(q=>q*q<=p&&p%q===0))P.push(p);
function shapes(){
 const ps=P.filter(p=>3<=p&&p<=89), full=ps.map(p=>(1n<<BigInt(p))-1n);
 const bits=ps.map(p=>Array.from({length:p},(_,i)=>1n<<BigInt(i)));
 const mask=ps.map(()=>1n), word=[0], count=[], out={56:[],57:[],58:[],59:[],60:[]};
 let nodes=0;
 function go(s,last){
  nodes++; const n=word.length;count[n]=(count[n]??0)+1;if(out[n])out[n].push(word.slice());
  if(n>=89)return;
  outer:for(let d=2;d<=14;d+=2){if(last!==null&&Math.abs(d-last)%3!==2)continue;const a=s+d,undo=[];
   for(let j=0;j<ps.length;j++){
    const u=mask[j]|bits[j][a%ps[j]];
    if(u===full[j]){for(let [k,v] of undo)mask[k]=v;continue outer;}
    if(u!==mask[j]){undo.push([j,mask[j]]);mask[j]=u;}
   }
   word.push(a);go(a,d);word.pop();for(let [j,v] of undo)mask[j]=v;
  }
 }
 go(0,null);
 if(nodes!==3051626||out[59].length!==18||out[60].length!==2||count.length!==61)throw Error("shape census");
 return out;
}




const S=shapes(), report={};
for(const n of [57,58]){
 const G=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])>>2&1)), K=n===57?10:7;
 let T=S[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])>>1&1));
 const census=[];
 for(let d=0;T[0].length>=K;d++,T=T.map(r=>r.slice(1).map((x,i)=>x^r[i])))for(let j=0;j+K<=T[0].length;j++){
  const f=new Map;T.forEach((r,i)=>{const a=r.slice(j,j+K).join('');if(!f.has(a))f.set(a,[]);f.get(a).push(i)});
  if([...f.values()].some(x=>x.length>2))continue;
  const E=[...f.values()].filter(x=>x.length===2), A=(1<<E.length)-1, L=G[0].length;
  const cols=G[0].map((_,i)=>E.reduce((m,[a,b],k)=>m|((G[a][i]^G[b][i])<<k),0));
  const rows=E.map((_,i)=>cols.flatMap((v,j)=>(v>>i&1)?[j]:[]));
  const cache=new Map;
  function mon(t){
   const w=t.join();if(cache.has(w))return cache.get(w);
   const z=E.reduce((m,[a,b],k)=>m|((t.every(i=>G[a][i])^t.every(i=>G[b][i]))<<k),0);
   cache.set(w,z);return z;
  }
  const best=[null,null,null];
  for(let s=1;s<=6&&best.some(x=>!x);s++){
   const seen=new Set;
   function check(t){
    const B=Array(E.length).fill(0);function add(x){while(x){const i=31-Math.clz32(x);if(!B[i]){B[i]=x;return;}x^=B[i];}}
    function solved(){let x=A;while(x){const i=31-Math.clz32(x);if(!B[i])return false;x^=B[i];}return true;}
    for(let a of t)add(cols[a]);
    if(!best[0]&&solved())best[0]=t;
    for(let a of t)for(let b of t)if(a<b)add(mon([a,b]));
    if(!best[1]&&solved())best[1]=t;
    for(let a of t)for(let b of t)for(let c of t)if(a<b&&b<c)add(mon([a,b,c]));
    if(!best[2]&&solved())best[2]=t;
   }
   function rec(mask,t){
    if(best.every(x=>x))return;
    const z=t.join();if(seen.has(z))return;seen.add(z);
    if(t.length===s){if(mask===A)check(t);return;}
    if(mask===A){for(let i=0;i<L;i++)if(!t.includes(i))rec(mask,[...t,i].sort((a,b)=>a-b));return;}
    let e=-1;for(let i=0;i<E.length;i++)if(!(mask>>i&1)&&(e<0||rows[i].length<rows[e].length))e=i;
    for(let i of rows[e])rec(mask|cols[i],[...t,i].sort((a,b)=>a-b));
   }
   rec(0,[]);
  }
  census.push({d,j,pairs:E.length,best});
 }
 report[n]=census;
}

const EXPECT={57:[[42,1,6,4,4],[42,3,6,4,4],[43,0,6,5,5],[43,1,5,5,5],[43,2,5,5,5],[43,3,6,5,5],[44,1,6,5,4]],58:[[42,3,6,5,5],[42,5,6,5,5],[44,3,5,4,4]]};
function eq(a,b){if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));}
for(const n of [57,58])eq(report[n].map(x=>[x.d,x.j,...x.best.map(t=>t.length)]),EXPECT[n]);
function edges(n,k,d,j){
 const G=S[n].map(w=>w.slice(1).map((v,i)=>v-w[i]));
 let T=G.map(g=>g.map(x=>x>>1&1));for(let l=0;l<d;l++)T=T.map(r=>r.slice(1).map((x,i)=>x^r[i]));
 const F=new Map;T.forEach((r,i)=>{const z=r.slice(j,j+k).join('');if(!F.has(z))F.set(z,[]);F.get(z).push(i);});
 return {G,E:[...F.values()].flatMap(f=>f.flatMap((a,i)=>f.slice(i+1).map(b=>[a,b])))};
}
function witness(n,k,d,j,taps,degree){
 const {G,E}=edges(n,k,d,j);
 const W=G.map(g=>taps.reduce((a,i,j)=>a|((g[i]>>2&1)<<j),0));
 const M=Array.from({length:(1<<taps.length)-1},(_,m)=>m+1).filter(m=>m.toString(2).replaceAll('0','').length<=degree);
 const P=M.map(m=>E.reduce((v,[a,b],i)=>v|(Number(((W[a]&m)===m)!==((W[b]&m)===m))<<i),0));
 let sol;for(let i=1;i<(1<<M.length);i++){if(P.reduce((v,x,j)=>v^((i>>j&1)?x:0),0)!==((1<<E.length)-1))continue;
  const a=M.filter((_,j)=>i>>j&1);if(!sol||a.length<sol.length)sol=a;
 }
 if(!sol)throw Error('missing witness');return sol;
}
const W1=witness(57,10,42,1,[0,21,54,55],2),W2=witness(57,10,43,1,[0,37,53,54,55],1);
function certificate(n,k,d,j,forced,one,two,dual){
 const {G,E}=edges(n,k,d,j);
 const D=E.map(([a,b])=>G[a].flatMap((v,i)=>(v^G[b][i])>>2&1?[i]:[]));
 for(const i of forced)if(!D.some(v=>v.length===1&&v[0]===i))throw Error('not forced');
 const R=D.filter(a=>!a.some(i=>forced.includes(i)));
 for(const a of R){
  if(!one.some(i=>a.includes(i)))throw Error('one-fold cover');
  if(two.filter(i=>a.includes(i)).length<2)throw Error('two-fold cover');
 }
 if(dual===1){if(!R.length)throw Error('no residual edge');}
 else {
  const Y=[...new Map(R.map(a=>[a.join(),a])).values()];
  if(!Y.some((a,i)=>Y.slice(i+1).some((b,j)=>Y.slice(i+j+2).some(c=>!a.some(p=>b.includes(p)&&c.includes(p))))))throw Error('triple dual absent');
 }
}
certificate(56,11,43,0,[0,1,53,54],[9,38],[9,38,44],1.5);
certificate(57,10,44,1,[0,55],[12],[12,12],1);
certificate(58,7,44,3,[1,55],[16],[16,16],1);
console.log({EXPECT,W1,W2});
