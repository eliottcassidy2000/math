'use strict';

function rank(rows,n) {
 rows=rows.slice();let k=0;
 for(let j=0;j<n;j++){
  let a=k;while(a<rows.length&&!(rows[a]>>j&1))a++;
  if(a===rows.length)continue;
  [rows[a],rows[k]]=[rows[k],rows[a]];
  for(let i=k+1;i<rows.length;i++)if(rows[i]>>j&1)rows[i]^=rows[k];
  k++;
 }
 return k;
}
function cuts(A,S,balanced){
 const n=A.length,N=(1<<n)-1,T=N^S,L=[],R=[];
 for(let i=0;i<n;i++)(S>>i&1?L:R).push(i);
 if(!L.length||!R.length)return 0;
 if(!balanced)return rank(L.map(i=>A[i]&T),n)+rank(R.map(i=>A[i]&S),n);
 return rank(L.slice(1).map(i=>{
  let x=(A[i]^A[L[0]])&T;
  if(x>>R[0]&1)x^=T;return x;
 }),n);
}
function H(A){
 const n=A.length,M=1<<n,E=new Float64Array(M*n);
 for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;
 let h=0;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){
  const a=E[m*n+i];if(!a)continue;
  if(m===M-1)h+=a;
  for(let f=A[i]&~m;f;f&=f-1){const j=31-Math.clz32(f&-f);E[(m|1<<j)*n+j]+=a;}
 }
 return h;
}
function board(n,b){
 const A=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,b>>>=1)if(b&1)A[i]|=1<<j;else A[j]|=1<<i;return A;
}
function strong(A){let N=(1<<A.length)-1;for(let i=0;i<A.length;i++){let f=1<<i,g;do{g=f;A.forEach((r,j)=>{if(f>>j&1)f|=r;});}while(g!==f);if(f!==N)return false;}return true;}

const ok=(v,m)=>{if(!v)throw Error(m);};
const X=[32,29,17,5,9,30],Y=[28,33,18,6,10,29];
for(let a=1;a<32;a++)ok(cuts(X,a,false)===cuts(Y,a,false),'all labelled cut entropies');
ok(strong(X)&&strong(Y)&&H(X)===27&&H(Y)===33,'strong counterexample');
function chain(n){return Array.from({length:n},(_,i)=>((1<<n)-1)^((1<<(i+1))-1));}
function sub(Q,children){
 let R=[],starts=[],j=0;for(const a of children){starts.push(j);j+=a.length;}
 children.forEach((A,i)=>{
  let ext=0;children.forEach((B,j)=>{if(Q[i]>>j&1)ext|=((1<<B.length)-1)<<starts[j];});
  for(const row of A)R.push((row<<starts[i])|ext);
 });
 return R;
}
function cover(A){
 const n=A.length,M=1<<n,c=Array(n+1).fill(0);
 function recursion(S,prev,k){
  if(S===M-1){c[k]++;return;}
  for(let next=0;next<n;next++)if(!(S>>next&1)){
   if(prev<0||A[prev]>>next&1)recursion(S|1<<next,next,k);
   if(prev>=0)recursion(S|1<<next,next,k+1);
  }
 }
 if(n)recursion(0,-1,1);else c[0]=1;
 return c;
}
function coeff(r){
 const a=Array(r+2).fill(0);
 function rec(m,s,t,prev,used){
  if(s===r&&t===r){a[used]++;}
  if(used<r+1&&(prev===2||prev===-1))rec(m+1,s,t,0,used+1);
  if(s<r&&(prev===0||prev===-1))rec(m,s+1,t,1,used);
  if(t<r&&(prev===1||prev===-1))rec(m,s,t+1,2,used);
 }
 rec(0,0,0,-1,0);
 // Empty module and omitted Y/Z only occur at r=0.
 a[0]=0;
 const b=cover(chain(r)),out=a.map(x=>x);
 // Full coefficients: place Y/Z as up to r runs, with each ordered cover counted.
 out.fill(0);
 function weighted(s,t,j,prev){
  if(j>0&&b[s]&&b[t])out[j]+=b[s]*b[t];
  if(j<r+1&&(prev===2||prev===-1))weighted(s,t,j+1,0);
  if(s<r&&(prev===0||prev===-1))weighted(s+1,t,j,1);
  if(t<r&&(prev===1||prev===-1))weighted(s,t+1,j,2);
 }
 weighted(0,0,0,-1);
 return out;
}
const factorial=n=>n===0?1:n*factorial(n-1);
for(let r=0;r<=4;r++){
 const c=coeff(r);ok(c[r+1]===factorial(r)**2,'triangular leading coefficient');
 for(const A of [chain(3),[2,4,1],X,Y]){
   if(A.length+2*r>13)continue;
   const direct=H(sub([2,4,1],[A,chain(r),chain(r)]));
   const pred=c.reduce((a,v,i)=>a+v*(cover(A)[i]||0),0);
   ok(direct===pred,'exact cyclic boundary probe');
 }
 console.log(JSON.stringify({r,c}));
}
for(let n=3;n<=10;n++){
 let A=chain(n);
 for(let s=1;s<(1<<(n-1));s++){
  const C=Array.from({length:n-1},(_,i)=>((s>>i)^(s>>(i+1)))&1).reduce((a,b)=>a+b,0);
  ok(cuts(A,s,false)===C,'transitive area law');
 }
 for(let j=1;j<n-1;j++){
  let Q=A.slice();for(let i=0;i<n;i++)if(i!==j){Q[i]^=1<<j;Q[j]^=1<<i;}
  ok(H(Q)===2+(2**j-1)*(2**(n-j-1)-1),'switch hides exponential growth');
  for(let s=1;s<(1<<(n-1));s++)ok(cuts(A,s,true)===cuts(Q,s,true),'balanced ranks switching invariant');
 }
}

const probes=(a,m)=> H(sub([2,4,1],[a,chain(m),chain(m)]));
const a=[14,20,24,18,1],b=[6,12,24,17,3];
function ep(A,u,start){
 const r=A.length===1?[]:A.map((a,i)=>i===u?null:(a&((1<<u)-1))|((a>>(u+1))<<u)).filter(a=>a!==null);
 let n=0;
 function rec(m,x){
  if(m===(1<<A.length)-1){n++;return;}
  for(let j=0;j<A.length;j++)if(!(m>>j&1)&&(start?A[x]>>j&1:A[j]>>x&1))rec(m|1<<j,j);
 }
 rec(1<<u,u);return n;
}
ok([a,b].every(w=>H(w)===15&&w.every((_,i)=>ep(w,i,true)===3&&ep(w,i,false)===3)),'equal all singleton ports');
ok(probes(a,1)===123&&probes(b,1)===135,'first returning probe separates');
const a7=[102,104,114,21,99,8,40],b7=[102,96,114,23,99,8,40];
ok([a7,b7].every(w=>H(w)===69&&ep(w,3,true)===3&&ep(w,3,false)===3),'equal seven-site single port');
ok(probes(a7,1)===1185&&probes(b7,1)===1137,'arc flip seen at reentry');
const q=[20,1,2,7,14],r=[14,12,8,16,7];
ok(cover(q).join()===cover(r).join(),'invisible flip: all ordered covers');
ok([0,1,2].every((i)=>probes(q,i)===[9,93,1965][i]&&probes(r,i)===probes(q,i)),'invisible flip: sample contexts');
function apex(A,M){const n=A.length;return A.map((r,i)=>r+((M>>i&1)<<n)).concat([((1<<n)-1)^M]);}
const low=apex([24,1,3,6,14],2),high=apex([92,117,24,82,32,13,52],4);
ok(H(low)===37&&H(high)===259&&probes(low,1)===413&&probes(high,1)===4715,'sevenfold is not context universal');
console.log('All labelled entropy cuts, ordered-cover probes and exact Chan–Pak interfaces checked.');
