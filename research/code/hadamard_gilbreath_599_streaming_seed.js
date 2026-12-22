// Exact named-wheel Gilbreath seed transducer. Run with Node.js.
const M=16290089,N=1<<20,K=74999,D=120;
const f=new Uint16Array(M+1);
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
let p=[];for(let x=3;x<=M;x+=2)if(!f[x])p.push(x);
if(p[N]!==M)throw Error("bit tape");
function check(cut,budget=5000000,excluded=new Set()){
 let c=[];for(let x=3;x<=M;x+=2)if((!f[x]||f[x]>cut)&&!excluded.has(x))c.push(x);
 let E=new Int32Array(N+1),L=new Int32Array(N+1);
 for(let i=1,j=0;i<=N;i++){do{j++}while((c[j]^p[i])&2);E[i]=j;}
 for(let i=N-1,j=L[N]=c.length-1;i>=0;i--){do{j--}while((c[j]^p[i])&2);L[i]=j;}
 let flex=0;for(let i=1;i<=K;i++)if(E[i]!==L[i])flex++;
 let states=[{j:0,v:[],node:{j:0,prev:null}}],count=0,peak=1,total=1,merges=0,flexTransitions=0;
 for(let i=1;i<=K;i++){
   const next=[],m=new Set(),len=Math.min(i,D+1);
   for(const st of states)for(let j=Math.max(st.j+1,E[i]);j<=L[i];j++)if(!((c[j]^p[i])&2)){
     ++count;if(E[i]!==L[i])flexTransitions++;
     let v=new Uint16Array(len);v[0]=(c[j]-c[st.j])/2;
     if(v[0]!==((c[j]-c[st.j])/2))throw Error("overflow");
     for(let r=1;r<len;r++)v[r]=Math.abs(v[r-1]-st.v[r-1]);
     if(v[len-1]>1){
       let a=[c[j]],node=st.node;for(let k=0;k<121&&node;k++,node=node.prev)a.push(c[node.j]);a.reverse();
       return {cut,flex,count,peak,total,merges,flexTransitions,bad:{i,apex:v[len-1],positions:a}};
     }
     let key=j+"|"+String.fromCharCode(...v);if(m.has(key)){merges++;continue}
     m.add(key);next.push({j,v,node:{j,prev:st.node}});
   }
   if(!next.length)throw Error("no completion");
   states=next;peak=Math.max(peak,next.length);total+=next.length;
   if(count>budget)return {cut,flex,count,peak,total,merges,flexTransitions,stopped:i};
 }
 return {cut,flex,count,peak,total,merges,flexTransitions,max:1,final:states.length}
}

function assert(ok,msg){if(!ok)throw Error(msg)}
function direct(positions){
  let a=positions.slice(1).map((x,i)=>(x-positions[i])/2);
  for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);
  return a[0];
}
for(const [cut,drop,success] of [[599,0,true],[593,0,false],[593,779299,true]]){
  const r=check(cut,5000000,new Set(drop?[drop]:[]));
  assert(!!r.max===success&&!r.stopped,"unexpected seed result");
  if(r.bad){
    assert(r.bad.i===62496&&direct(r.bad.positions)===2,"literal witness");
    assert(r.bad.positions.filter(x=>x%599===0).join()==="779299","single 599 guard");
    assert(r.bad.positions.every((x,i)=>!((x^p[r.bad.i-121+i])&2)),"named bits");
  }
  console.log(JSON.stringify({cut,drop,success,...r}));
}
