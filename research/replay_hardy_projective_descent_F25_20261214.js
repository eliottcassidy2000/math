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

const {Q,M,S,pow}=field(5,2,[2,0]),I=Q,d=2;
const A=[2,6,7,10,11,16,17,21,23],set=new Set(A),V=Array.from({length:Q+1},(_,i)=>i),F=V.map(x=>x===I?I:pow(x,5));
const ht=(u,v)=>u===I?(v===I?0:1):v===I?S[0][1]:S[u][v];
const witnesses=[];
for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b){
 const T=F.map(x=>x===a?I:M[M[ht(x,b)][ht(c,a)]][pow(M[ht(x,a)][ht(c,b)],Q-2)]);
 if(!A.every(x=>set.has(T[x])))continue;
 const o=cycle(T,V).reduce(lcm,1);witnesses.push([a,b,c,o/d]);
}
if(JSON.stringify(witnesses)!=="[[0,1,10,4],[10,5,23,4],[17,25,0,4],[23,14,17,4]]")throw Error(JSON.stringify(witnesses));
console.log(witnesses);
