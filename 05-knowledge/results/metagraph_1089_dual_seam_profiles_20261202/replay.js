"use strict";

function paths(n,x,pin=0) {
 const pairs=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)pairs.push([i,j]);
 const A=Array.from({length:n},()=>Array(n).fill(false));
 for(let i=0;i<n-1;i++)A[i][i+1]=true;
 for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(x&(1<<k))A[j][i]=true;else A[i][j]=true;}
 const p=[],ans=new Set();
 const dfs=used=>{
   if(p.length===n){if((pin&2)&&p[n-1]!==n-1)return;let y=0;for(let k=0;k<pairs.length;k++){const [i,j]=pairs[k];if(A[p[j]][p[i]])y|=1<<k;}ans.add(y);return;}
   for(let v=0;v<n;v++)if(!(used&(1<<v))&&(p.length?A[p.at(-1)][v]:(!(pin&1)||v===0))){p.push(v);dfs(used|(1<<v));p.pop();}
 };dfs(0);return ans;
}

function axis(n,x){
 const p=[];for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)p.push([i,j]);
 let y=0;for(let k=0;k<p.length;k++){const [i,j]=p[k];if(x&(1<<k))y|=1<<p.findIndex(([a,b])=>a===n-1-j&&b===n-1-i);}
 return y;
}
const check=(x,msg)=>{if(!x)throw Error(msg)};
function same(l,r){return l.slice().sort((a,b)=>a-b).join()===r.slice().sort((a,b)=>a-b).join()}
function maskList(n,t,u,pin){
 const full=(1<<((n-1)*(n-2)/2))-1,S=paths(n,t);
 return [...paths(n,u,pin)].map(x=>x^full).filter(x=>S.has(x));
}
function block(n,t,u,v,A,B,pins,outer=false){
 check(axis(n,u)===v,"reflection");
 for(const p of pins){
   check(same(A,maskList(n,t,u,p)),`first sign at width ${n}, pin ${p}`);
   check(same(B,maskList(n,t,v,p)),`second sign at width ${n}, pin ${p}`);
 }
 if(outer)for(const x of [t,u])check(!paths(n,x).has(axis(n,x)),`nonself converse width ${n}, mask ${x}`);
}
block(8,25784,75056,9648,[681118,1496151],[1633947,1664783,1973853],[0,1,2,3],true);
block(6,92,42,296,[963,981],[455],[3]);
block(7,1336,188,6544,[28581,31683],[14511],[3]);
block(8,22068,25380,140072,[1744411,1891863,1956951],[970255,2017886,2018063],[0,1,2,3],true);
block(7,948,1448,4552,[25559,14717],[28253,19735],[0,1,2,3],true);
for(let n=1;n<=8;n++){
 const U=(1<<((n-1)*(n-2)/2))-1;
 block(n,0,U,U,[0],[0],[3]);
}
console.log("Verified rooted templates, both central parities, and nonself-converse outer blocks.");


function rows(n, mask, full=false) {
 const out=Array(n).fill(0); let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++) {
   if(!full&&j===i+1) out[i]|=1<<j;
   else if(mask&(1<<k++))out[j]|=1<<i;
   else out[i]|=1<<j;
 }
 return out;
}
function H(out){
 const n=out.length,N=1<<n;
 const counts=new Uint32Array(N*n);
 for(let i=0;i<n;i++)counts[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){
   const v=counts[s*n+i];if(!v)continue;
   let t=out[i]&~s;
   while(t){const z=t&-t;t^=z;counts[(s|z)*n+(31-Math.clz32(z))]+=v;}
 }
 return counts.slice((N-1)*n).reduce((a,b)=>a+b,0);
}
function changes(out){
 const q=[];
 for(let i=0;i<out.length;i++)for(let j=i+1;j<out.length;j++){
   out[i]^=1<<j;out[j]^=1<<i;q.push([i,j,H(out)]);
   out[i]^=1<<j;out[j]^=1<<i;
 }
 return q;
}

block(3,1,0,0,[1],[1],[3]);
block(4,2,1,4,[6],[3],[3]);
block(6,10,9,520,[1014],[],[3],true);
block(7,185,674,12928,[28510],[],[3],true);
for(const [n,m,h] of [[8,25784,651],[6,92,43],[7,1336,135],[6,10,19],[7,185,81],[7,674,23],[3,1,3],[4,2,5]])check(H(rows(n,m))===h,"Hamiltonian count");
const reach=out=>out.every((_,i)=>{
 let s=1<<i,t; do {t=s;out.forEach((u,j)=>{if(t&(1<<j))s|=u})}while(s!==t);
 return s===(1<<out.length)-1;
});
check(reach(rows(6,10))&&reach(rows(7,185)),"strong cores");
check(H(rows(6,20,true))===19&&H(rows(6,84,true))===23&&(20^84)===64,"prior physical reversal");
console.log("Verified order/height separation, both neutral collars, and rooted height 19/81 examples.");


function Z(out,q){
  const n=out.length,N=1<<n,P=Array(N).fill(0n),dp=Array(N*n).fill(0n);P[0]=1n;
  for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1n;
  for(let s=1;s<N;s++)for(let i=0;i<n;i++){
    const a=dp[s*n+i];P[s]+=a;if(!a)continue;let t=out[i]&~s;
    while(t){const b=t&-t;t^=b;dp[(s|b)*n+31-Math.clz32(b)]+=a;}
  }
  let z=Array(N).fill(0n);z[0]=1n;
  for(let j=0;j<q;j++){
   const next=Array(N).fill(0n);
   for(let s=0;s<N;s++)for(let t=s;;t=(t-1)&s){next[s]+=z[s^t]*P[t];if(t===0)break;}
   z=next;
  }
  return z[N-1];
}

block(6,57,29,712,[993],[567],[3]);
block(5,6,6,20,[57],[43],[3]);
for(const [n,m,data] of [[3,1,[3,12,33]],[5,6,[11,100,465]],[6,57,[33,336,1881]]]){
 for(let q=1;q<=3;q++)check(Z(rows(n,m),q)===BigInt(data[q-1]),"slot profile");
}
let cap=0;for(let m=0;m<64;m++)cap=Math.max(cap,H(rows(5,m)));
check(cap===15,"order-five height maximum");
const tri=Z(rows(3,1),3),small=Z(rows(5,6),3),compact=Z(rows(6,57),3);
check(tri**2n===1089n,"third read");
check((9n*compact)*155n===tri*small*171n,"ratio of padded third reads");
console.log("Verified the 1089 height pump and the two different slot profiles at the same order.");
