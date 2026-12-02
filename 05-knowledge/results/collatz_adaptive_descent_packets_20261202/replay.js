const cap=29, open=Array(cap+1).fill(0), closed=open.slice(), packets=open.slice();
let strongest=null,mixed1=null;
function check(b){if(!b)throw Error("invariance");}
function visit(k,x,y,A,B,M){
  open[k]++;
  if(k===cap)return;
  for(let d=0;d<2;d++){
    const u=x+d*M,v=y+d*A,odd=v%2;
    const C=odd?3*A:A,E=odd?3*B+M:B,w=(odd?3*v+1:v)/2,N=2*M;
    check(Number.isSafeInteger(w)&&Number.isSafeInteger(E));
    if(C>=N){visit(k+1,u,w,C,E,N);continue;}
    closed[k+1]++;
    const D=N-C;
    const p=u===0?N:u===1?1+N:u;
    const f=Math.floor(E/D);
    const t=Math.max(0,1+Math.floor((f-p)/N));
    check((p+t*N)*D>E);
    if(t){check((p+(t-1)*N)*D<=E);packets[k+1]+=t;if(!strongest||t>strongest.t)strongest={k:k+1,p,D,E,t};}
    if(u===1&&f>=1&&!mixed1)mixed1={k:k+1,u,D,E,f};
  }
}
visit(0,0,0,1,0,1);
for(let k=1;k<=cap;k++)check(open[k]+closed[k]===2*open[k-1]);
console.log({cap,openAtCap:open[cap],leaves:closed.reduce((a,b)=>a+b),exceptions:packets.reduce((a,b)=>a+b),strongest,mixed1});
