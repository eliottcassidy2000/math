
function data(n,m){
 const A=new Uint16Array(n);let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b++){if((m>>b)&1)A[i]|=1<<j;else A[j]|=1<<i;}
 return A;
}
function profiles(A) {
 const n=A.length,U=(1<<n)-1, dp=(A)=>{
  const D=new Int32Array((U+1)*n);
  for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(D[s*n+i]){let x=A[i]&~s;while(x){let j=x&-x;x^=j;D[(s|j)*n+31-Math.clz32(j)]+=D[s*n+i];}}
  return D;
 };
 const B=dp(Array.from(A,(_,i)=>A.reduce((z,v,j)=>z|((v>>i&1)<<j),0))),E=dp(A),h=Int32Array.from({length:U+1},(_,s)=>s?E.slice(s*n,(s+1)*n).reduce((a,b)=>a+b):1);
 const W=new Int32Array(U+1);
 for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){W[s]+=h[t]*h[s^t];if(!t)break;}
 return Array.from(A,(_,i)=>{
  let x=0,y=0,d=0;for(let s=1;s<=U;s++)if(s>>i&1){x+=B[s*n+i]*h[U^s];y+=E[s*n+i]*h[U^s];d+=B[s*n+i]*W[U^s];}
  return [x,y,d,E[U*n+i]];
 });
}
function signChecker(P,ex){
 const n=P.length,pre=n>>1;
 function recur(i,j,x,y,z,q,v){if(i===j)return [[x,y,z,q,v]];return [-1,0,1].flatMap(k=>recur(i+1,j,x+k*P[i][0],y+k*P[i][1],z+k*P[i][2],q+k*P[i][3],[...v,k]));}
 const X=recur(0,pre,0,0,0,0,[]),Y=recur(pre,n,0,0,0,0,[]);
 const key=(x,y,q)=>x+','+y+(ex?','+q:'');
 const bank=new Map;
 for(const [x,y,z,q,v] of X){const s=key(x,y,q);const z0=bank.get(s)||[];if(z0.every(t=>t[0]!==z))bank.set(s,z0.length===2?z0:[...z0,[z,v]]);}
 for(const [x,y,z,q,v] of Y){const u=bank.get(key(-x,-y,-q))?.find(t=>t[0]+z!==0);if(u)return {signs:[...u[1],...v],amplitude:u[0]+z};}
}

function block(A){
 const n=A.length,U=(1<<n)-1, DP=new Int32Array((U+1)*n);
 for(let i=0;i<n;i++)DP[(1<<i)*n+i]=1;
 for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(DP[s*n+i]){let x=A[i]&~s;while(x){let j=x&-x;x^=j;DP[(s|j)*n+31-Math.clz32(j)]+=DP[s*n+i];}}
 const h=Int32Array.from({length:U+1},(_,s)=>s?DP.slice(s*n,(s+1)*n).reduce((a,b)=>a+b):1);
 const w=new Int32Array(U+1);
 for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){w[s]+=h[t]*h[s^t];if(!t)break;}
 let W=0;for(let t=U;;t=(t-1)&U){W+=h[t]*w[U^t];if(!t)break;}
 const D=Array.from({length:n},(_,i)=>{let a=0;for(let s=1;s<=U;s++)if(s>>i&1)a+=DP[s*n+i]*w[U^s];return a;});
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const g=gcd(W,w[U]),digits=D.map(x=>x/D.reduce(gcd,0));const a=W/g,b=w[U]/g,ring=new Set();let S=new Set([0]);
 if(a>U+1)return {a,b,digits,g,c:0,res:0,W,W2:w[U],D};
 for(const d of digits)S=new Set([...S].flatMap(x=>[x,x+d]));
 for(const x of S)ring.add(x%a);
 let c=0,count=1,last=-2,span=[];
 for(const x of [...S].sort((a,b)=>a-b)){if(x===last+1)count++;else count=1;if(count>c){c=count;span=[x-c+1,x];}last=x;}
 return {a,b,digits,g,c,res:ring.size,W,W2:w[U],D,span};
}

const bank=[[126,28,8,16,36,78,30],[126,12,8,16,38,78,30],[78,68,72,82,103,79,0],[70,68,72,83,103,79,0],[106,108,105,112,103,64,0],[126,124,40,48,36,64,28],[126,84,88,82,96,78,0]];

const seen=new Set(), A=159,B=16,mod=(x,m)=>(x%m+m)%m;
const lists=bank.map(t=>{
 const p=block(t);if(p.W2!==432||p.W!==4293)throw Error("wrong radix");
 const k=[...p.D].sort((a,b)=>a-b).join();
 if(seen.has(k))throw Error("duplicate type");seen.add(k);
 let S=new Set([0]);
 for(const d of p.D)S=new Set([...S].flatMap(v=>[v-d,v,v+d]));
 const h=Array.from({length:A},()=>[]);
 for(let d of S)if(d%3===0&&Math.abs(d/3)<=723)h[mod(d/3,A)].push(d/3);
 return h;
});
const cover=Array(A).fill(0);
for(const type of lists)for(let u=0;u<A;u++)if(type[u].length)cover[u]++;
if(Math.min(...cover)!==3)throw Error('wrong single-step type diversity');
let min=49,witness;
for(let z=0;z<A*A;z++){
 let count=0,u=z%A;
 for(let i=0;i<lists.length;i++){
  let t=new Set();
  for(const d of lists[i][u]){
   const next=mod(B*(z-d)/A,A);
   for(let j=0;j<lists.length;j++)if(lists[j][next].length)t.add(j);
  }
  count+=t.size;
 }
 if(count<min){min=count;witness=z;}
}
if(min!==17)throw Error('wrong two-step type diversity');
console.log({bank,minimumTypes:3,minimumOrderedTypePairs:min,leastWitness:witness,listedAdvancePairs:A*A});
