
function toroidalCostas(p,cap){
 const A=Array(p).fill(-1),rules=Array.from(A,()=>[]),F=(1<<p)-1,mod=x=>(x%p+p)%p;
 const inv=Array.from(A,(_,x)=>x?A.findIndex((_,y)=>mod(x*y)===1):0);
 const seen=new Set();
 function forbid(v){
   let c=Array(p).fill(0);for(let [a,b] of v)c[mod(a)]=mod(c[mod(a)]+b);
   const fst=c.find(x=>x);
   if(!fst)throw Error('zero rule');
   c=c.map(a=>mod(a*inv[fst]));let s=c.join();
   if(seen.has(s))return;seen.add(s);
   const t=[];for(let i=1;i<p;i++)if(c[i])t.push([i,c[i]]);
   for(let [v,b] of t)rules[v].push([inv[b],t]);
 }
 for(let d=1;d<=p>>1;d++){
 const rs=Array.from(A,(_,u)=>u).filter(u=>u!==0&&u!==d);
 for(let i=0;i<rs.length;i++){
   let k=rs[i];
   forbid([[k,1],[k-d,-1],[d,-1],[-d,1]]);
   for(let j=i+1;j<rs.length;j++){let l=rs[j];forbid([[k,1],[k-d,-1],[l,-1],[l-d,1]]);}
 }}
 A[0]=0;A[1]=1;
 let nodes=0,complete=true;
 function go(used){
  if(++nodes>cap){complete=false;return false;}
  let v=-1,done=0,avail=p+1,free=F&~used;
  for(let i=1;i<p;i++)if(A[i]<0){
   let m=free;
   for(let [iv,t] of rules[i]){
    let s=0,ok=true;
    for(let [j,a] of t)if(j!==i){if(A[j]<0){ok=false;break;}s+=a*A[j];}
    if(ok)m&=~(1<<mod(-s*iv));
   }
   let z=0;for(let b=m;b;b&=b-1)z++;
   if(z===0)return false;
   if(z<avail){avail=z;v=i;done=m;}
  }
  if(v<0)return true;
  for(let m=done;m&&complete;m&=m-1){
   let bit=m&-m;A[v]=31-Math.clz32(bit);if(go(used|bit))return true;A[v]=-1;
  }
  return false;
 }
 let found=go(3);
 return {p,nodes,complete,found,A,rules:seen.size};
}

function check(p,A){
const mod=x=>(x%p+p)%p;if(A[0]!==0||A[1]!==1||new Set(A).size!==p)return false;
for(let d=1;d<p;d++){
 let s=new Set();
 for(let k=1;k<p;k++)if(k!==d)s.add(mod(A[k]-A[mod(k-d)]));
 if(s.size!==p-2||s.has(0)||s.has(mod(A[d]-A[p-d])))return false;
}
return true;
}
for(const [p,want,nodes] of [[3,true,2],[5,false,5],[7,true,7],[11,false,1920],[13,false,17429]]){
 const z=toroidalCostas(p,3000000);
 if(!z.complete||z.found!==want||z.nodes!==nodes||(want&&!check(p,z.A)))throw Error(JSON.stringify(z));
 console.log(z);
}
