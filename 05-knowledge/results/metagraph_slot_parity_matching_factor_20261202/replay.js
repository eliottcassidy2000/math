'use strict';
const ok=(p,m)=>{if(!p)throw Error(m);};
function board(n){
 const pairs=[],at=Array.from({length:n},()=>new Int32Array(n).fill(-1));
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++){at[i][j]=pairs.length;pairs.push([i,j]);}
 const m=pairs.length,S=(1<<m)-1,ax=pairs.map(([i,j])=>at[n-1-j][n-1-i]);
 const tau=x=>ax.reduce((z,a,i)=>z+(x>>i&1)*(1<<a),0);
 const reps=[],C=new Int32Array(S+1).fill(-1);
 for(let x=0;x<=S;x++)if(C[x]<0){
  let r=new Uint32Array(n);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(j===i+1||!(x>>at[i][j]&1))r[i]|=1<<j;else r[j]|=1<<i;
  const t=[],id=reps.length;reps.push(x);
  function visit(s){
   if(t.length===n){
    let y=0;for(let u=0;u<m;u++){let [i,j]=pairs[u];if(!(r[t[i]]>>t[j]&1))y|=1<<u;}
    ok(C[y]===-1||C[y]===id,'classes consistent');C[y]=id;return;
   }
   for(let a=t.length?r[t[t.length-1]]&~s:((1<<n)-1);a;a&=a-1){
    const v=31-Math.clz32(a&-a);t.push(v);visit(s|1<<v);t.pop();
   }
  }
  visit(0);ok(C[x]===id,'representative visited');
 }
 return {C,reps,tau,S};
}
function matrix(n){
 const {C,reps,tau,S}=board(n),N=reps.length,tc=reps.map(x=>C[tau(x)]);
 const F=[],P=[],I=new Map(),J=new Map();
 tc.forEach((j,i)=>{if(i===j){I.set(i,F.length);F.push(i);}else if(i<j){P.push([i,j]);J.set(i,P.length-1);J.set(j,P.length-1);}});
 const blue=Array(F.length).fill(0n),black=Array(P.length).fill(0n),A=Array(N).fill(0n);
 const sizes=Array(N).fill(0),fix=Array(N).fill(0),bd=Array(F.length+P.length).fill(0),qd=Array(F.length+P.length).fill(0);
 const fold=i=>I.has(i)?I.get(i):F.length+J.get(i);
 const toggle=(M,i,j)=>{if(i!==j){M[i]^=1n<<BigInt(j);M[j]^=1n<<BigInt(i);}};
 for(let x=0;x<=S;x++){
  const i=C[x],y=x^S,j=C[y],t=tau(x);
  sizes[i]++;if(t===x)fix[i]++;
  if(x>y)continue;
  toggle(A,i,j);
  if(t===x){toggle(blue,I.get(i),I.get(j));qd[fold(i)]++;qd[fold(j)]++;}
  else if(x===Math.min(x,y,t,tau(y))){
   bd[fold(i)]++;bd[fold(j)]++;
   if(J.has(i)&&J.has(j))toggle(black,J.get(i),J.get(j));
  }
 }
 ok(sizes.every(x=>x%2===1),'slot oddness');
 F.forEach((i,b)=>ok(fix[i]%2===1&&qd[b]===fix[i]&&2*bd[b]+qd[b]===sizes[i],'F degree'));
 P.forEach(([i,j],b)=>ok(sizes[i]===sizes[j]&&bd[b+F.length]===sizes[i]&&qd[b+F.length]===0,'P degree'));
 function bit(M,i,j){return Number(M[i]>>BigInt(j)&1n);}
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)ok(bit(A,i,j)===bit(A,tc[i],tc[j]),'commutation');
 for(const [i,u] of I)for(const [j,v] of I)ok(bit(A,i,j)===bit(blue,u,v),'fixed quotient');
 for(let i=0;i<P.length;i++)for(let j=0;j<P.length;j++)ok((bit(A,P[i][0],P[j][0])^bit(A,P[i][0],P[j][1]))===bit(black,i,j),'pair-sum quotient');
 return {N,F,P,A,blue,black};
}
function rank(X){
 const M=X.slice();let i=0;
 for(let j=0;j<M.length;j++){
  const b=1n<<BigInt(j);let k=i;while(k<M.length&&!(M[k]&b))k++;if(k===M.length)continue;
  [M[i],M[k]]=[M[k],M[i]];for(let u=i+1;u<M.length;u++)if(M[u]&b)M[u]^=M[i];i++;
 }
 return i;
}
// Binary coefficient encoding: bit j is the parity of j-edge matchings.
function mu(X){
 const cache=new Map([[0n,1n]]);
 function rec(S){
  if(cache.has(S))return cache.get(S);
  let u=S&-S,i=0;for(let b=u;b>1n;b>>=1n)i++;
  const R=S^u;let z=rec(R);
  for(let d=X[i]&R;d;d&=d-1n)z^=rec(R^(d&-d))<<1n;
  cache.set(S,z);return z;
 }
 return rec((1n<<BigInt(X.length))-1n);
}
function mul(a,b){let z=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)z^=a;return z;}
const out=[];
for(let n=3;n<=7;n++){
 const {N,F,P,A,blue,black}=matrix(n),r=[A,blue,black].map(rank);
 ok((r[0]===N)===(r[1]===F.length&&r[2]===P.length),'perfect matching parity');
 if(n===6)ok(mu(blue)===0b1010101n&&mu(black)===0b10111011n,'order-six parity factors');
 if(n<=5)ok(mu(A)===mul(mu(blue),mul(mu(black),mu(black))),'independent matching counts');
 out.push([n,N,F.length,P.length,...r]);
}
ok(out.map(r=>r.join(',')).join(';')==='3,2,2,0,2,2,0;4,4,2,1,2,2,0;5,12,8,2,8,8,0;6,56,12,22,48,12,18;7,456,88,184,448,80,184','exact ranks');
console.log(out.map(r=>r.join(',')).join('\n'));
