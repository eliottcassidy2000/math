// Run with node replay.mjs.
const ck=(x,s)=>{if(!x)throw Error(s);};
const mod=(a,m)=>(a%m+m)%m;
const g=(a,b)=>b?g(b,a%b):Math.abs(a);
const ID=[1,0,0,1],mul=([a,b,c,d],[s,t,u,v])=>[a*s+b*u,a*t+b*v,c*s+d*u,c*t+d*v];
const sub=(a,b)=>a.map((x,i)=>x-b[i]), trace=a=>a[0]+a[3];
for(let k=1;k<=3;k++){
 const q=2**k;
 let t=1;while(mod(5*t*t+3,4*q)!==0)t+=4;
 const split=[[[1,0,0,-1],[0,1,1,0]],[[0,1,1,0],[1,0,0,-1]]];
 const elliptic=[[[2,5,-1,-2],[0,5*t,t,0]],[[1,1,-2,-1],[t,2*t,2*t,-t]]];
 for(const pair of [split,elliptic]){
  const B=pair.map(([I,J])=>[ID,I,J,mul(I,J)]);
  for(const [I,J] of pair){
    const W=mul(sub(J,ID),sub(I,ID));
    ck(trace(W)===2&&W.every(x=>x%2===0),"divided trace");
    const H=W.map(x=>x/2);
    ck(H.some(x=>mod(x,2)!==0)&&sub(mul(H,H),H).every(x=>x%2===0),"residue projector");
    const lines=[[1,0],[0,1],[1,1]];
    const stable=lines.filter(([a,b])=>[I,J].every(M=>{
      const [c,d,e,f]=M;return mod(a*(e*a+f*b)-b*(c*a+d*b),2)===0;
    }));
    ck(stable.length===1,"only neighboring stable line");
  }
  let n=0;
  for(let a=0;a<q;a++)for(let b=0;b<q;b++)for(let c=0;c<q;c++)for(let d=0;d<q;d++){
   if(B.every(M=>M[0].every((_,j)=>mod(a*M[0][j]+b*M[1][j]+c*M[2][j]+d*M[3][j],q)===0))){
    n++;ck(a===0||a===q/2,"half-trace code");
   }
  }
  ck(n===2,"one invisible bit");
 }
}
function rank(r,n){
 const u=r.slice();let s=0;
 for(let j=0;j<n;j++){
    const i=u.findIndex((a,i)=>i>=s&&(a>>j&1));
    if(i<0)continue;[u[i],u[s]]=[u[s],u[i]];
    for(let k=s+1;k<u.length;k++)if(u[k]>>j&1)u[k]^=u[s];s++;
 }return s;
}
for(let n=3;n<=19;n+=2)for(let a=1;a<n;a++)for(let b=1;b<n;b++){
 const R=Array.from({length:n},(_,i)=>(1<<mod(i+a,n))^(1<<mod(i-a,n))^(1<<mod(i+b,n))^(1<<mod(i-b,n)));
 const r=g(n,a-b)+g(n,a+b)-g(g(n,a-b),g(n,a+b));
 ck(n-rank(R,n)===r,"cyclic mismatch rank");
}
for(let k=1;k<=8;k++){
 const q=2**k,D=(a)=>a.map((_,i)=>mod(a[(i+1)%5]+a[(i+4)%5]-a[(i+2)%5]-a[(i+3)%5],q));
 const K=Array.from({length:5},()=>1);
 ck(D(K).every(x=>x===0),"constant mode");
 const W=Array.from({length:4},(_,j)=>Array.from({length:5},(_,i)=>i===j?1:i===4?-1:0));
 const inW=D(W[0]);ck(mod(inW.reduce((x,y)=>x+y,0),q)===0,"difference modes");
 ck(q**4===2**(4*k)&&q**4*q/2===2**(5*k-1),"depth quotients");
}
console.log("hidden bit in both actual models, half projectors, cyclic rank and depth profiles passed");
