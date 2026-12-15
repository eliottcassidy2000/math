const assert=require('node:assert/strict');
const f=[1,-40,2160,-100800,2822400],g=f.slice().reverse();
const mod=(x,p)=>((x%p)+p)%p;
const pow=(a,n,p)=>{let x=1;for(let i=0;i<n;i++)x=x*a%p;return x};
const inv=(a,p)=>pow(mod(a,p),p-2,p);
const ev=(f,a,p)=>f.reduceRight((s,c)=>mod(s*a+c,p),0);
const df=f=>f.slice(1).map((x,i)=>x*(i+1));
const roots=(f,p)=>Array.from({length:p},(_,x)=>x).filter(x=>ev(f,x,p)===0);
function rem(a,b,p){
 const q=a.map(n=>mod(n,p));for(let i=q.length-1;i>=b.length-1;i--){
   const c=mod(q[i]*inv(b.at(-1),p),p);
   for(let j=0;j<b.length;j++)q[i-b.length+1+j]=mod(q[i-b.length+1+j]-c*b[j],p);
 }return q.slice(0,b.length-1);
}
assert.deepEqual(roots(f,17),[]);
for(let a=0;a<17;a++)for(let b=0;b<17;b++)assert(!rem(f,[a,b,1],17).every(x=>x===0));
assert.deepEqual(roots(f,13),[1]);assert(ev(df(f),1,13)!==0);
assert.deepEqual(roots(f,11),[1,9]);assert(roots(f,11).every(x=>ev(df(f),x,11)!==0));
function M(f,A,j,p){return mod(A.reduce((s,a)=>s+pow(a,j+2,p)*ev(df(f),a,p),0),p);}
assert.equal(M(f,[1,9],1,11),8);assert.equal(M(g,[1,5],1,11),5);
assert.deepEqual(rem([...Array(10).fill(0),1],g,11),[3,6,0,3]);
const counts={};let exceptions=[];
for(let p=11;p<=5000;p++){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(j=>p%j===0))continue;
 const A=roots(f,p);
 if(A.some(x=>x===0||ev(df(f),x,p)===0))continue;
 const B=A.map(x=>inv(x,p)); const j=(P,S)=>{for(let d=1;d<=S.length;d++)if(M(P,S,d,p))return d;return 0};
 const left=j(f,A),right=j(g,B);
 counts[left+':'+right]=(counts[left+':'+right]||0)+1;
 if((left!==({0:0,1:1,2:1,4:4})[A.length])||right!==Math.min(1,A.length))exceptions.push([p,A.length,left,right]);
}
console.log({counts,exceptions});

const remZ=(v,q)=>{let c=v.slice();for(let j=c.length-1;j>=4;j--)for(let k=0;k<4;k++)c[j-4+k]-=c[j]*q[k];return [...c,0n,0n,0n,0n].slice(0,4)};
const det=(M)=>{let a=M.map(r=>r.slice()),sgn=1n,last=1n,n=a.length;for(let i=0;i<n-1;i++){if(!a[i][i]){const j=a.findIndex((r,k)=>k>i&&r[i]);if(j<0)return 0n;[a[i],a[j]]=[a[j],a[i]];sgn=-sgn;}const d=a[i][i];for(let x=i+1;x<n;x++)for(let y=i+1;y<n;y++)a[x][y]=(a[x][y]*d-a[x][i]*a[i][y])/last;for(let x=i+1;x<n;x++)a[x][i]=0n;last=d;}return sgn*a[n-1][n-1];};
const prod=xs=>xs.reduce((a,b)=>a*b,1n);
const A=[2822400n,-67200n,2160n,-60n,1n],B=g.map(BigInt),dZ=q=>q.slice(1).map((x,i)=>x*BigInt(i+1));
function mat(s,q){return Array.from({length:4},(_,j)=>remZ([...Array(j).fill(0n),...s],q));}
assert.equal(det(mat(dZ(A),A)),2n**24n*3n**7n*5n**7n*7n**7n); // determinant invariant under transpose
function pairNorm(q){
 const C=mat([0n,0n,0n,...dZ(q)],q),p=[];
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)p.push([i,j]);
 const W=p.map(()=>p.map(()=>0n));
 const put=(i,j,c,x)=>{if(i!==j){const k=p.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));W[k][c]+=i<j?x:-x;}};
 for(let c=0;c<p.length;c++){const [i,j]=p[c];for(let a=0;a<4;a++){put(a,j,c,C[i][a]);put(i,a,c,C[j][a]);}}
 return det(W);
}
assert.equal(pairNorm(A),-(2n**72n*3n**18n*5n**20n*7n**20n));
assert.equal(pairNorm(B),-(2n**72n*3n**13n*5n**20n*7n**9n*571n*857n*1741n*12637n));
assert.equal(remZ([...Array(10).fill(0n),1n],B)[3],2n**14n*5n**5n*2381n);
const anomaly = [];
for(const p of [571,857,1741,2381,12637]){
 const A=roots(f,p),B=A.map(a=>inv(a,p));
 const first=(f,A)=>[1,2,3,4].find(k=>M(f,A,k,p))||0;
 anomaly.push([p,A.length,first(f,A),first(g,B)]);
}
assert.deepEqual(anomaly,[[571,0,0,0],[857,2,1,1],[1741,2,1,1],[2381,0,0,0],[12637,2,1,2]]);
console.log({anomaly});
