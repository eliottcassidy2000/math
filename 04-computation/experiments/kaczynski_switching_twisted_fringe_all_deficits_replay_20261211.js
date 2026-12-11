const gcd=(a,b)=>b?gcd(b,a%b):a;
const fact=n=>n<2?1n:BigInt(n)*fact(n-1);
function* parts(n,cap=n){if(!n){yield [];return;}
 for(let j=1;j<=Math.min(n,cap);j++)for(const p of parts(n-j,j))yield [j,...p];}
function trace(L,sgn){
 const n=L.reduce((a,b)=>a+b,0),N=n*(n-1)/2,rows=[new Map([[0,1n]])];
 while(rows.length<=N)rows.push(new Map);
 let top=0;
 function add(m,b,w){for(let j=top;j>=0;j--)for(const [s,c] of rows[j]){
  const r=rows[j+m],k=s^b;r.set(k,(r.get(k)??0n)+BigInt(w)*c);
 }top+=m;}
 for(let i=0;i<L.length;i++){
  const x=L[i];
  for(let j=0;j<Math.floor((x-1)/2);j++)add(x,0,sgn**x);
  if(x%2===0)add(x/2,1<<i,-(sgn**(x/2)));
  for(let j=0;j<i;j++){
   const y=L[j],g=gcd(x,y),m=x*y/g,b=((y/g&1)<<i)^((x/g&1)<<j);
   for(let p=0;p<g;p++)add(m,b,sgn**m);
  }
 }
 return rows.map(r=>r.get(0)??0n);
}
function dim(n){
 const N=n*(n-1)/2,F=fact(n),out=[Array(N+1).fill(0n),Array(N+1).fill(0n)];
 for(const L of parts(n)){
  let den=1n;const M=new Map;
  for(const l of L){den*=BigInt(l);M.set(l,(M.get(l)??0)+1);}
  for(const c of M.values())den*=fact(c);
  const a=trace(L,1),b=L.filter(l=>l%2===0).length%2?trace(L,-1):a;
  for(let j=0;j<=N;j++){out[0][j]+=F/den*a[j];out[1][j]+=F/den*b[j];}
 }
 return out.map(a=>a.map(x=>{if(x%F)throw Error("integrality");return x/F;}));
}

const pops=x=>{let c=0;while(x){x&=x-1n;c++}return c};
function asymmetric(rows){const n=rows.length;let C=rows.map(pops);
 for(let r=0;r<n;r++){const D=rows.map((row,i)=>{const a=[];for(let j=0;j<n;j++)if((row>>BigInt(j))&1n)a.push(C[j]);a.sort((x,y)=>x-y);return C[i]+":"+a.join(",");});const M=new Map();let E=D.map(x=>{if(!M.has(x))M.set(x,M.size);return M.get(x)});if(M.size===n)return true;if(new Set(C).size===M.size)return false;C=E;}return false;
}
function graph(n,j,limit){
 let st=(Math.imul(n,278609)+Math.imul(j,35671)+31)>>>0;
 const rand=m=>{st=(Math.imul(st,1664525)+1013904223)>>>0;return Math.floor((st/4294967296)*m)};
 let E=[];for(let u=0;u<n-1;u++)for(let v=u+1;v<n-1;v++)E.push([u,v]);const m=E.length;
 for(let s=0;s<limit;s++){const d=2*Math.round(n/4)+2*(rand(9)-4),k=j-d;if(k<0||k>m)continue;
   const ids=E.map((_,i)=>i),row=Array(n).fill(0n),p=Array(n-1).fill(0);
   for(let i=0;i<k;i++){const g=i+rand(m-i);[ids[g],ids[i]]=[ids[i],ids[g]];const [u,v]=E[ids[i]];p[u]^=1;p[v]^=1;row[u]|=1n<<BigInt(v);row[v]|=1n<<BigInt(u);}
   if(k+p.reduce((a,b)=>a+b,0)!==j)continue;
   for(let i=0;i<n-1;i++)if(p[i]){row[i]|=1n<<BigInt(n-1);row[n-1]|=1n<<BigInt(i)}
   if(asymmetric(row)){let D=row.map(pops);if(D.some(x=>x&1)||D.reduce((a,b)=>a+b,0)!==2*j)throw Error("invalid certificate");return s;}
 }return -1;
}
const f=n=>n*n-4.5*n+2;
function n0(t){let n=((4-2*t)%8+8)%8;if(!n)n=8;while(f(n)<t)n+=8;return n}
const edges=(n,t)=>(n*n-2.5*n-t)/2;
function petals(n,j){
 if(n<4||j<0||j>n*(n-2)/2)return false;
 if(j===n-1)return n%4===0||n>=22;
 const B=n%4===0?(3*n-6)/2:(3*n-16)/2;
 if(j<=B){let m=j-n+2,d=n%4===0?0:2,c=j-3*m-(d?10:0);return m>=d+1&&c>=0&&c%4===0;}
 const l=(j-B)%4===0?0:1,M=(n-(n%4===0?2:16))/2-3*l,T=(j-B+2*l)/4;
 return M>=1&&T>=0&&T%1===0&&M*(M-1)/2>=T;
}
const small=new Map([4,6,8,10,12].map(n=>[n,dim(n)[1]]));const allowedMiss=[3,7,11,53,57,135,245];
const done={small:0,petal:0,asym:0,special:0,exceptions:[],next:[]};let maxTrial=0;
for(let t=0;t<=1911;t++){
 const n=n0(t),j=edges(n,t);if(n<=12){done.small++;if(!small.get(n)[j])done.exceptions.push(t);continue;}
 if(t===135||t===245){if(j!==n-1||n%4!==2)throw Error("wrong polygon exclusion");done.exceptions.push(t);continue;}
 if(t===131||t===375){done.special++;continue;}
 if(petals(n,j)){done.petal++;continue;}
 const q=graph(n,j,n>=18?4000:1200);if(q<0)throw Error("unexpected missing "+[t,n,j]);done.asym++;maxTrial=Math.max(maxTrial,q);
}
if(String(done.exceptions)!==String(allowedMiss))throw Error("exceptions "+String(done.exceptions));
for(const t of done.exceptions){const n=n0(t)+8,j=edges(n,t);if(t===3||t===7||t===11){done.next.push([t,n,j,"marked missing branches"]);continue;}if(petals(n,j)){done.next.push([t,n,j,"petal"]);continue;}const q=graph(n,j,12000);if(q<0)throw Error("no delayed graph "+[t,n,j]);done.next.push([t,n,j,q]);}
console.log({done,maxTrial});
