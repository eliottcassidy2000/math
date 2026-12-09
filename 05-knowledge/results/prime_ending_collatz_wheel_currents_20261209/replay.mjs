// node replay.mjs
const ck=(b,s)=>{if(!b)throw Error(s);},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const wh=w=>Array.from({length:w},(_,i)=>i).filter(i=>gcd(i,w)===1).map(i=>i%10);
const cf=(A,a,b)=>A.map((_,j)=>A.reduce((s,d,i)=>{
  const v=A[(i+j+1)%A.length];return s+(d===a&&v===b)-(d===b&&v===a);
},0));
const pf=a=>{let s=0;return a.map(x=>s+=x);};
ck(eq(wh(30),[1,7,1,3,7,9,3,9]),"30 wheel");
ck(eq(cf(wh(30),3,7),[1,-2,1,0,-1,2,-1,0]),"30 x");
ck(eq(cf(wh(30),3,9),[0,1,0,0,0,-1,0,0]),"30 y");
ck(eq(cf(wh(10),3,9),[0,0,0,0]),"10 y");
for(const w of [210,2310]){
  const a=wh(w),p=cf(a,3,7),q=cf(a,3,9),r=cf(a,7,9);
  ck(p.every((x,i)=>x+q[i]===r[i]),"mirror "+w);
  ck(p.reduce((s,x)=>s+x,0)===0&&q.reduce((s,x)=>s+x,0)===0,"tails "+w);
  for(const v of [p,q]){
    const V=pf(pf(v));ck(V[0]>0&&V.every(x=>x>=0),"polynomial "+w);
  }
}
ck(eq(wh(420),[...wh(210),...wh(210)]),"squared wheel");
const N=2_000_000, sieve=new Uint8Array(N+1), D=[1,3,7,9];
sieve[0]=sieve[1]=1;
for(let p=2;p*p<=N;p++)if(!sieve[p])for(let k=p*p;k<=N;k+=p)sieve[k]=1;
const b=[0,0,0,0], off=new Uint8Array(N+1);
for(let m=15;m+4<=N;m+=30) if(!sieve[m-4]&&!sieve[m+4]){
  b[Number(!sieve[m-2])+2*Number(!sieve[m+2])]++;
  off[m-2]=off[m+2]=1;
}
function currents(drop){
  const M=D.map(()=>D.map(()=>0));let start=-1,last=-1;
  for(let p=3;p<=N;p++)if(p!==5&&!sieve[p]&&!(drop&&off[p])){
    const i=D.indexOf(p%10);
    if(last<0)start=i;else M[last][i]++;
    last=i;
  }
  M[last][start]++;
  const j=(i,k)=>M[i][k]-M[k][i];
  return [j(1,2),(j(0,2)+j(1,3))/2,(j(1,3)-j(0,2))/2];
}
ck(eq(b,[2776,919,932,294]),"blocks");
ck(eq(currents(false),[747,2659,30]),"original current");
ck(eq(currents(true),[453,1733.5,36.5]),"spliced current");
for(let n=3;n<=8;n++){
  let h=0;function rec(last,bits){
    if(!bits){h++;return;}
    for(let v=0;v<n;v++)if((bits>>v&1) && (last<0 || last<v&&!(last===0&&v===n-1) || last===n-1&&v===0))rec(v,bits^(1<<v));
  }
  rec(-1,(1<<n)-1);ck(h===1+2**(n-2),"backward arc");
}
const mod=(x,m)=>(x%m+m)%m;
for(let x=0;x<5;x++){
  const R=(v,s)=>mod(s===1?3-v:2-v,5);
  ck(R(R(x,-1),1)===(x+1)%5,"rail translation");
  ck(R(mod(-x,5),1)===mod(-R(x,-1),5),"rail mirror");
}
const gp=(r,i,u,v)=>[r*u-i*v,r*v+i*u];let A=[1,0],re=0,im=0;
for(const p of [2,3,7,11,13,17,19,23]){
  const r=p%5,d=(p-1)**2;A=gp(...A,r===4?1-4/d:1,r===2?2/d:r===3?-2/d:0);
}
ck(A[0]>1.909&&A[0]<1.910&&A[1]>1.572&&A[1]<1.573,"finite product");
for(let k=0;k<100;k++){re+=3/((5*k+1)*(5*k+4));im+=1/((5*k+2)*(5*k+3));}
ck(re>.863&&re+3/(25*99)<.866&&im>.203&&im+1/(25*99)<.206,"grouped series");
console.log("all passed", currents(false),currents(true),b,A);
