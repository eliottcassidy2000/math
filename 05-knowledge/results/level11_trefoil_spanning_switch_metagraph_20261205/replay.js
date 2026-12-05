
const q=11,O=[...Array(12).keys()],inf=q,m=x=>(x%q+q)%q, chi=x=>m(x)===0?0:[1,3,4,5,9].includes(m(x))?1:-1;
const vec=i=>i===inf?[-1,0]:[i,1];
function act(A,i){const [x,y]=vec(i), z=m(A[0]*x+A[1]*y),w=m(A[2]*x+A[3]*y);
if(!w)return [inf,chi(-z)];let a=1;while(m(a*w)!==1)a++;return [m(a*z),chi(w)];}
const S=[0,-1,1,0],T=[1,1,0,1],D=[2,0,0,1],R=[0,-1,1,1];
function apply(A,g){let b=0;for(let i of O){let [j,c]=act(A,i);b|=(((g>>i)&1)^(c===-1?1:0))<<j;}return b>>inf?b^4095:b;}
function cycles(A,sgn){const seen=new Set,z=[];for(let i of O)for(let b=0;b<(sgn?2:1);b++){let x=i,y=b,h=0;while(!seen.has(x+12*y)){seen.add(x+12*y);let [j,s]=act(A,x);x=j;if(sgn&&s===-1)y^=1;h++;}if(h)z.push(h);}return z.sort((a,b)=>a-b);}
function orbits(gen){let U=new Set(),Q=[];for(let g=0;g<2048;g++)if(!U.has(g)){U.add(g);const L=[g];for(let i=0;i<L.length;i++)for(let A of gen){let t=apply(A,L[i]);if(!U.has(t)){U.add(t);L.push(t);}}Q.push(L);}return Q;}
const A=(i,j)=>i===j?0:i===inf?1:j===inf?-1:chi(j-i);
const n=12, N=1<<n,dp=new Uint32Array(N*n);
function h(g){const a=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&A(i,j)*((g>>i^g>>j)&1?-1:1)===1)a[i]|=1<<j;
 dp.fill(0);for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let x=s;x;x&=x-1){let i=31-Math.clz32(x&-x), c=dp[s*n+i];if(c)for(let y=a[i]&~s;y;y&=y-1){const b=y&-y;dp[(s|b)*n+31-Math.clz32(b)]+=c;}}
 let z=0;for(let i=0;i<n;i++)z+=dp[(N-1)*n+i];return z;
}

const assert=x=>{if(!x)throw Error("check failed");};
const equal=(x,y)=>assert(JSON.stringify(x)===JSON.stringify(y));
equal([S,R,T].map(x=>cycles(x,true)),[[4,4,4,4,4,4],[6,6,6,6],[1,1,11,11]]);
for(const M of [S,T,D])for(const x of O)for(const y of O)if(x!==y){
 const [u,c]=act(M,x),[v,d]=act(M,y);
 assert(A(u,v)===chi(M[0]*M[3]-M[1]*M[2])*c*d*A(x,y));
}
const Os=orbits([S,T,D]), I=Array(2048);
Os.forEach((L,i)=>L.forEach(g=>I[g]=i));
const sizes=Os.map(L=>L.length), heights=Os.map(L=>h(L[0]));
const mat=Os.map(L=>{const g=L[0], c=[0,0,0,0];for(let v=0;v<12;v++)c[I[g^(v===11?2047:1<<v)]]++;return c});
equal(sizes,[24,264,1320,440]);
equal(heights,[95095,196815,236447,256023]);
equal(mat,[[1,11,0,0],[1,1,10,0],[0,2,7,3],[0,0,9,3]]);
assert(heights.reduce((t,x,i)=>t+x*sizes[i],0)===479001600);
console.log({sizes,heights,mat});
