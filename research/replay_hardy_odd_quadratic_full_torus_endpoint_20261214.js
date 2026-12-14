const gcd=(a,b)=>b?gcd(b,a%b):a, lcm=(a,b)=>a/gcd(a,b)*b;
function field(p,a,low){
 const Q=p**a;
 const dig=x=>Array.from({length:a},(_,i)=>Math.floor(x/p**i)%p);
 const D=Array.from({length:Q},(_,x)=>dig(x)), M=Array.from({length:Q},()=>Array(Q)), S=Array.from({length:Q},()=>Array(Q));
 for(let x=0;x<Q;x++)for(let y=0;y<Q;y++){
  let c=Array(2*a-1).fill(0);for(let i=0;i<a;i++)for(let j=0;j<a;j++)c[i+j]=(c[i+j]+D[x][i]*D[y][j])%p;
  for(let i=2*a-2;i>=a;i--)for(let j=0;j<a;j++)c[i-a+j]=(c[i-a+j]-c[i]*low[j]+p*p)%p;
  M[x][y]=c.slice(0,a).reduce((b,v,i)=>b+v*p**i,0);
  S[x][y]=D[x].reduce((b,v,i)=>b+(v-D[y][i]+p)%p*p**i,0);
 }
 const pow=(x,n)=>{let t=1;for(;n;n=Math.floor(n/2),x=M[x][x])if(n%2)t=M[t][x];return t;};
 for(let x=1;x<Q;x++)if(pow(x,Q-1)!==1)throw Error('nonfield');
 return {Q,M,S,pow};
}
function cycle(P,nodes){
 const c=[],seen=new Set();for(const j of nodes)if(!seen.has(j)){let l=0,i=j;do{seen.add(i);i=P[i];l++;}while(i!==j);c.push(l);}return c.sort((a,b)=>a-b);
}

function check(q,low){
 const {Q,M,S,pow}=field(q,2,low),I=Q,V=Array.from({length:Q+1},(_,x)=>x);
 const F=V.map(x=>x===I?I:pow(x,q)), ht=(u,v)=>u===I?(v===I?0:1):v===I?S[0][1]:S[u][v];
 const W=[], reps=new Map();
 function C(P){const out=[],seen=new Set();for(const x of V)if(!seen.has(x)){let c=[],i=x;do{seen.add(i);c.push(i);i=P[i];}while(i!==x);out.push(c);}return out;}
 for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b){
  const T=F.map(x=>x===a?I:M[M[ht(x,b)][ht(c,a)]][pow(M[ht(x,a)][ht(c,b)],Q-2)]);
  const cy=C(T),s=cy.map(x=>x.length).reduce(lcm,1)/2;
  W.push({T,s});
  if(s===q-1&&cy.filter(x=>x.length===1).length===2&&!reps.has('full split'))reps.set('full split',{cy,s});
  if(s===q+1&&cy.some(x=>x.length===2)&&!reps.has('full nonsplit'))reps.set('full nonsplit',{cy,s});
 }
 for(const [type,{cy,s}] of reps){
  if(s&(s-1))continue;
  const counts={};
  for(let b=0;b<(1<<cy.length);b++){
    const A=cy.filter((_,i)=>(b>>i)&1).flat();if(A.length<3||A.length>Q-2)continue; const X=new Set(A);
    let v=s;for(const w of W)if(w.s<v&&A.every(x=>X.has(w.T[x])))v=w.s;
    counts[A.length+':'+v]=(counts[A.length+':'+v]??0)+1;
    if((type==='full nonsplit'||A.length%(2*s)!==1)&&v!==1)throw Error('must descend');
  }
  console.log({q,type,s,counts});
 }
}
check(3,[1,0]);check(5,[2,0]);check(7,[1,0]);
