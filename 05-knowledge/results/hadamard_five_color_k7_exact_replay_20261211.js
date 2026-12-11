"use strict";
const q=5, Q=3125, N=Q*Q, p=[1];for(let i=1;i<=10;i++)p[i]=5*p[i-1];
const E=[];for(let i=1;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);
const mod=x=>(x%5+5)%5;
const decode=(z,k)=>{let a=[];for(let i=0;i<k;i++){a.push(z%5);z=z/5|0;}return a;};
const encode=a=>a.reduce((z,v,i)=>z+v*p[i],0);
const digits=Array.from({length:Q},(_,i)=>decode(i,5));
const add=new Uint16Array(N);
for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){let z=0;for(let i=0;i<5;i++)z+=((digits[a][i]+digits[b][i])%5)*p[i];add[a*Q+b]=z;}
function matrix(z,n=6){
 let g=Array.from({length:n},()=>new Int8Array(n));
 E.forEach(([i,j],t)=>{g[i][j]=z%5;g[j][i]=mod(-g[i][j]);z=z/5|0;});return g;
}
const tab=[];
for(let gen=0;gen<=5;gen++){
 const perm=[0,1,2,3,4,5];if(gen<5)[perm[gen],perm[gen+1]]=[perm[gen+1],perm[gen]];
 const scale=gen===5?2:1,T=[new Int32Array(Q),new Int32Array(Q)];
 for(let m=0;m<2;m++)for(let z=0;z<Q;z++){
   const g=matrix(z*(m?Q:1));
   T[m][z]=encode(E.map(([i,j])=>mod(scale*(g[perm[i]][perm[j]]+g[perm[0]][perm[i]]-g[perm[0]][perm[j]]))));
 }
 tab.push(T);
}
const avoid=new Uint16Array(Q*1024);
for(let f=0;f<Q;f++){let j=f*1024;for(let z=0;z<Q;z++)if(digits[z].every((v,i)=>v!==digits[f][i]))avoid[j++]=z;if(j!==(f+1)*1024)throw Error("rectangle");}
function hasBalanced(g){
 for(let k=0;k<7;k++){
   const a=k===0?1:0;let good=true;
   for(let i=a+1;i<7;i++)if(i!==k)for(let j=i+1;j<7;j++)if(j!==k&&mod(g[a][i]+g[i][j]-g[a][j]))good=false;
   if(good)return true;
 }
 return false;
}
let representatives=0,visits=0,nonextensions=0,nonextensionOrbits=0,goodExtensionRows=0,maxOrbit=0;
const seen=new Uint8Array(N),stack=new Int32Array(2880);
function audit(z){
 if(z===0)return;
 const g=matrix(z,7), tested=new Uint8Array(Q), x=[0];let n=0;
 function dfs(i){
   if(i===6){
     for(let v=1;v<5;v++){
       let f=0;for(let h=1;h<6;h++)f+=mod(v-x[h])*p[h-1];
       for(let k=f*1024;k<(f+1)*1024;k++)if(!tested[avoid[k]]){tested[avoid[k]]=1;if(++n===Q)return true;}
     }
     return false;
   }
   for(let v=1;v<5;v++){
     let ok=true;
     for(let j=1;j<i;j++)if(mod(v-x[j]-g[j][i])===0){ok=false;break;}
     if(ok){x[i]=v;if(dfs(i+1))return true;}
   }
   return false;
 }
 dfs(1);goodExtensionRows+=n;
 if(n<Q)nonextensionOrbits++;
 for(let f=0;f<Q;f++)if(!tested[f]){
   nonextensions++;
   for(let i=1;i<6;i++){g[i][6]=digits[f][i-1];g[6][i]=mod(-g[i][6]);}
   if(!hasBalanced(g)){console.log({witness:g.map(a=>Array.from(a)),z,f});return true;}
 }
}
for(let z=0;z<N;z++)if(!seen[z]){
 if(audit(z))break;
 representatives++;seen[z]=1;stack[0]=z;let end=1;
 for(let read=0;read<end;read++){
   const v=stack[read],lo=v%Q,hi=v/Q|0;
   for(const T of tab){
     const a=T[0][lo],b=T[1][hi];
     const w=add[(a%Q)*Q+b%Q]+Q*add[(a/Q|0)*Q+(b/Q|0)];
     if(!seen[w]){seen[w]=1;if(end>=stack.length)throw Error("orbit too big");stack[end++]=w;}
   }
 }
 visits+=end;maxOrbit=Math.max(maxOrbit,end);
}
console.log({representatives,visits,nonextensions,nonextensionOrbits,goodExtensionRows,maxOrbit,N});
if(representatives!==3856 || visits!==N || nonextensions!==44 || nonextensionOrbits!==8 || goodExtensionRows!==12046831 || maxOrbit!==2880)throw Error("incomplete audit");
