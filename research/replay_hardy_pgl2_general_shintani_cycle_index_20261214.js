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
function histogram(p,f,d,low){
 const {Q,M,S,pow}=field(p,f*d,low), q=p**f, I=Q, all=Array.from({length:Q+1},(_,x)=>x), base=all.filter(x=>x===I||pow(x,q)===x), F=all.map(x=>x===I?I:pow(x,q));
 // For odd characteristic use homogeneous determinants with their actual signs.
 const ht=(u,v)=>u===I ? (v===I?0:1) : v===I ? S[0][1]:S[u][v];
 const run=(V,fun)=>{for(const a of V)for(const b of V)if(a!==b)for(const c of V)if(c!==a&&c!==b)fun(V.reduce((P,x)=>{P[x]=x===a?I:M[M[ht(x,b)][ht(c,a)]][pow(M[ht(x,a)][ht(c,b)],Q-2)];return P;},[]));};
 const H=new Map(),J=new Map(),B=new Map();
 const add=(m,z)=>m.set(z,(m.get(z)??0)+1);
 run(all,P=>add(H,cycle(F.map(x=>P[x]),all).join()));
 run(base,P=>{
   const cb=cycle(P,base), order=cb.reduce(lcm,1), fixed=cb.filter(x=>x===1).length;
   let values=Array(Q+2).fill(0), C=[];
   for(let n=1;n<=Q+1;n++){const h=gcd(n,d);
    let v=(n/h)%order===0?q**h+1:fixed===0&&n%2===0&&d%2===0?2:fixed;
    for(let i=1;i<n;i++)if(n%i===0)v-=i*values[i];
    if(v<0||v%n)throw Error('cycle inversion');
    values[n]=v/n;while(v>0){C.push(n);v-=n;}
   }
   if(C.reduce((a,b)=>a+b,0)!==Q+1)throw Error('points');
   add(B,C.join());
 });
 const factor=Q*(Q*Q-1)/(q*(q*q-1));
 for(const [k,v] of B)J.set(k,v*factor);
 if(H.size!==J.size||[...H].some(([k,v])=>J.get(k)!==v))throw Error('mismatch '+[q,d]);
 function subsets(H){let c=Array(Q+2).fill(0n);
    for(const [t,v] of H){let a=Array(Q+2).fill(0n);a[0]=1n;for(const s of t.split(',').map(Number))for(let j=Q+1;j>=s;j--)a[j]+=a[j-s];a.forEach((x,i)=>c[i]+=BigInt(v)*x);}
    const g=BigInt(Q*(Q*Q-1));if(c.some(x=>x%g))throw Error('subsets');return c.map(x=>String(x/g));
 }
 const stable=subsets(H).slice(0,9); const eps2=d%2===0?q:(p===2?0:1), eps3=d%3===0?q+1:p===3?1:q%3===1?2:0; if(Number(stable[4])!==(q-2+3*eps2+2*eps3)/6)throw Error('cross ratio'); return {q,d,Q,types:H.size,stable};
}
const batch=[[2,1,2,[1,1]],[2,1,3,[1,1,0]],[2,1,4,[1,1,0,0]],[2,2,2,[1,1,0,0]],[2,1,5,[1,0,1,0,0]],[3,1,2,[1,0]],[3,1,3,[1,2,0]],[5,1,2,[2,0]],[7,1,2,[1,0]]];
for(const [p,f,d,m] of batch)console.log(histogram(p,f,d,m));
