// node replay.mjs
const ck=(u,s)=>{if(!u)throw Error(s);},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const edges=n=>Array.from({length:n},(_,i)=>Array.from({length:n-1-i},(_,j)=>[i,j+i+1])).flat();
const groups=F=>{const c={};for(let m=0;m<64;m++){const x=Array(4).fill(0);edges(4).forEach(([i,j],k)=>F(m>>k&1,i,j,x));const w=x.join();c[w]=(c[w]||0)+1;}return c;};
for(const [d,k] of Object.entries(groups((v,i,j,x)=>x[v?i:j]++))){
 const a=d.split(",").map(Number).sort().join("");ck(k===({"0123":1,"0222":2,"1113":2,"1122":4})[a],"marked degree fiber");
}
for(const [d,k] of Object.entries(groups((v,i,j,x)=>{x[i]+=v;x[j]+=v;}))){
 const [a,b,c,g]=d.split(",").map(Number),delta=[a+b-c-g,a+c-b-g,a+g-b-c].map(x=>x/2);
 const r=delta.filter(x=>!x).length,t=(a+b+c+g-2*(3-r))/4;
 const binom=(n,k)=>{let z=1;for(let i=0;i<k;i++)z=z*(n-i)/(i+1);return z;};
 ck(k===binom(r,t),"unsigned opposite-edge fiber");
}
const v=edges(4),mat=e=>Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>+ (i!==j&&e.includes(i)&&e.includes(j))));
function prod(A,B){return A.map(r=>B[0].map((_,j)=>+r.some((x,k)=>x&&B[k][j])));}
for(const e of v)for(const f of v){
 const P=prod(mat(e),mat(f)),s=e.filter(a=>f.includes(a)).length;
 ck(P.flat().reduce((a,b)=>a+b,0)===s,"local contact");
 if(s===2)ck(P.every((r,i)=>r.every((v,j)=>!v||i===j)),"return loops");
}
for(let k=1;k<=3;k++){
 const m=4**k,swap=i=>(i^1),shift=i=>(i+1)%m;
 const P=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(j===swap(i))));
 const Q=Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+(j===shift(i))));
 const bits=Array.from({length:m},(_,i)=>+(i%3===0||i%7===1));
 const N=P.map(r=>r.map((x,j)=>x&bits[j])), Z=prod(P,N);
 ck(Z.every((r,i)=>r.every((x,j)=>x===(i===j?bits[i]:0))),"loopless seam creation");
 const V=prod(Z,Q);
 ck(V.every((r,i)=>r[shift(i)]===bits[i]&&shift(i)!==i),"one global query");
}
const E=edges(7);
function *perms(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const r of perms(a.filter((_,j)=>j!==i)))yield[a[i],...r];}
function reads(m){
 const O=Array(7).fill(0);E.forEach(([i,j],k)=>{if(m>>k&1)O[j]|=1<<i;else O[i]|=1<<j;});
 for(const i of [0,1])for(let j=2;j<7;j++)ck(!!(O[i]>>j&1)===(j!==2),"seam contacts");
 const A=[];
 for(let r=1;r<=2;r++){let c=0;for(const P of perms([2,3,4,5,6,7,...(r===2?[8]:[])])){
   if(r===2&&P.indexOf(7)>P.indexOf(8))continue;
   if(P.slice(1).every((w,i)=>{const v=P[i];return v>=7&&w>=7?false:v>=7?w>=3:w>=7?v===2:!!(O[v]>>w&1);}))c++;
 }A.push(c);}
 return A;
}
const T=[12354,77890,528450,135234];
for(let i=0;i<4;i++)ck(eq(reads(T[i]),[11+2*i,6]),"four physical window readers");
console.log("exact degree fibers, forced contact products, loop readout and physical four-choice windows passed");


function dp(A){
const n=A.length,z=(1<<n)-1,T=new Uint32Array((z+1)*n),H=new Uint32Array(z+1);H[0]=1;
for(let i=0;i<n;i++)T[(1<<i)*n+i]=1;
for(let s=1;s<=z;s++)for(let i=0;i<n;i++){let c=T[s*n+i];if(!c)continue;H[s]+=c;let M=A[i]&~s;while(M){const a=M&-M,k=31-Math.clz32(a);T[(s|a)*n+k]+=c;M^=a;}}
return {T,H,z,n};}
function read(A){
const {T,H,z,n}=dp(A),M=z-1;
let a=0;for(let s=M;s;s=(s-1)&M)a+=T[(s|1)*n]*H[M^s];
const R=A.map((_,i)=>A.reduce((m,v,j)=>m|((v>>i&1)<<j),0));
const b=H[z]-dp(R).T[z*n]+H[M]-a;
return [a,b];}
function append(A,q){return [...A.map((x,i)=>q>>i&1?x:x|1<<A.length),q];}

const Ee=edges(6);
for(const [m,a,b] of [[75,18,-7],[139,18,-5],[18,18,-3],[357,18,-1],[312,32,1],[337,32,3],[144,32,5],[1315,32,7]]){
 const A=Array(6).fill(0);Ee.forEach(([i,j],k)=>{if(m>>k&1)A[j]|=1<<i;else A[i]|=1<<j;});ck(eq(read(A),[a,b]),"additional physical center");
}
const S=groups((v,i,j,x)=>x[v?i:j]++);
const low={2:[3,1,0,2],3:[3,0,1,2]},g=[1,2,1,2],h=[2,1,1,2];
for(const b of [2,3]){
 const a=low[b],c=[a[1],a[0],a[2],a[3]];
 ck([a,c,g,h].every(x=>S[x.join()])&&eq(a.map((x,i)=>x+b*g[i]),c.map((x,i)=>x+b*h[i])),"whole vector collision below radix four");
}
console.log("additional physical centers and radix minimality passed");
