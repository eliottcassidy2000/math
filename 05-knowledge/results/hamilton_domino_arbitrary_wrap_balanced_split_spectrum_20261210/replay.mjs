const gcd=(a,b)=>b?gcd(b,a%b):a;
function cycles(p){let a=0,S=new Uint8Array(p.length);for(let i=0;i<p.length;i++)if(!S[i]){a++;for(let j=i;!S[j];j=p[j])S[j]=1;}return a;}
function cases(q,r,B){
 const L=Math.ceil(q/(r+B)),a=r*L,D=Array(q).fill(r),isActive=new Uint8Array(q),pos=Array.from({length:q},(_,i)=>i),goal=Array.from({length:q},(_,i)=>i);
 const at=i=>Math.floor(i*q/a);
 for(let i=0;i<a;i++){const j=at(i);isActive[j]=1;D[j]=at(i+r)-j-r;goal[j]=at(i+r)%q;}
 for(let b=0;b<B;b++){
  const edges=[];
  for(let j=0;j<q;j++){
   let x=pos[j],y=pos[(j+1)%q];
   if(isActive[x]&&!isActive[y]&&D[x]&&D[y])edges.push(j);
  }
  for(const j of edges){const k=(j+1)%q;D[pos[j]]--;D[pos[k]]--;[pos[j],pos[k]]=[pos[k],pos[j]];}
 }
 if(D.some(Boolean))throw Error("routing timeout "+[q,r,B]);
 const p=Array(q);pos.forEach((x,i)=>p[x]=(i+r)%q);
 if(p.some((x,i)=>x!==goal[i])||cycles(p)!==q-r*(L-1))throw Error("incorrect split");
 const g=gcd(q,r),m=Array.from({length:q},(_,i)=>i);
 for(let j=0;j<g-1;j++){const x=j+(j%2)*g;if(m[x]!==x||m[x+1]!==x+1)throw Error("bridge collision");m[x]=x+1;m[x+1]=x;}
 if(cycles(m.map(x=>(x+r)%q))!==1)throw Error("incorrect bridge");
}
let n=0;
for(let q=3;q<=30;q++)for(let u=1;2*u<=q;u++)for(let b=u;b<=q;b++){cases(q,u,b);n++;}
let s=113;
function rnd(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>9)%n;}
for(let i=0;i<1800;i++){let q=31+rnd(200),u=1+rnd(Math.floor(q/2));cases(q,u,u+rnd(q-u+1));n++;}
console.log(n);
