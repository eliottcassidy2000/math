'use strict';

function tour(n,k){let S=Array.from({length:n},()=>Array(n).fill(0));for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k>>=1){S[i][j]=k&1?1:-1;S[j][i]=-S[i][j];}return S;}
function form(S){let n=S.length-1;return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>S[i][j]-S[i][n]+S[j][n]));}
function pf(A){if(!A.length)return 1;let x=0;for(let j=1;j<A.length;j++){const ids=Array.from({length:A.length-1},(_,i)=>i+1).filter(i=>i!==j);x+=(j%2?1:-1)*A[0][j]*pf(ids.map(i=>ids.map(k=>A[i][k])));}return x;}
const mask=S=>S.map(r=>r.reduce((s,a,i)=>s+(a===1?1<<i:0),0));
function H(A){const n=A.length,N=1<<n,E=new Float64Array(N*n);for(let i=0;i<n;i++)E[(1<<i)*n+i]=1;let h=0;
for(let s=1;s<N;s++)for(let i=0;i<n;i++){let z=E[s*n+i];if(!z)continue;if(s===N-1)h+=z;
for(let k=A[i]&~s;k;k&=k-1){let j=31-Math.clz32(k&-k);E[(s|1<<j)*n+j]+=z;}}return h;}
function strong(A){let n=A.length;for(let i=0;i<n;i++){let r=1<<i,z;do{z=r;for(let j=0;j<n;j++)if(r>>j&1)r|=A[j];}while(r!==z);if(r!==(1<<n)-1)return false;}return true;}

const ok=(x,m)=>{if(!x)throw Error(m);};
const dot=(a,b)=>a.reduce((u,v,i)=>u+v*b[i],0);
for(const n of [3,5]){
 const m=new Map;
 for(let k=0;k<2**(n*(n-1)/2);k++){
  const S=tour(n,k),M=form(S),h=H(mask(S)),p=Math.abs(pf(M));
  ok(p%2===1,'integral nondegeneracy');
  for(let i=0;i<n-1;i++)for(let j=i+1;j<n-1;j++){
   const arc=S[i][j],cyclic=arc===S[j][n-1]&&arc===S[n-1][i];
   ok(Math.abs(M[i][j])===(cyclic?3:1),'triangle defect');
  }
  const key=M.flat().join(),old=m.get(key);
  if(old){
   ok(h===old.h&&!strong(mask(S))&&!strong(mask(old.S)),'centered collision is nonstrong with same H');
   const sep=S.map((r,i)=>r[n-1]-old.S[i][n-1]);
   ok(new Set(sep).size===2&&S.every((r,i)=>r.every((x,j)=>x-old.S[i][j]===sep[i]-sep[j])),'cut rotation and no other ambiguity');
  }
  else m.set(key,{S,h});
 }
 console.log(JSON.stringify({n,centeredClasses:m.size}));
}
const paley=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>i===j?0:[1,2,4].includes((j-i+7)%7)?1:-1));
ok(Math.abs(pf(form(paley)))===49&&paley.every((r,i)=>r.every((_,j)=>dot(r,paley[j])===(i===j?6:-1))),'Paley seven attains volume bound');
const Q=(a)=>a.map((_,i)=>a.map((r,j)=>i===j?0:(r>>i&1)?-1:1));
for(const [r,h] of [[[22,16,2,7,12],9],[[24,17,3,6,12],15]]){
 ok(strong(r)&&H(r)===h&&Math.abs(pf(form(Q(r))))===5,'scalar volume can miss actual counts');
}
for(let n=3;n<=10;n++)for(let i=1;i<n-1;i++){
 const s=tour(n,2**(n*(n-1)/2)-1);
 // Construct the transitive sign matrix directly for n>8.
 for(let a=0;a<n;a++)for(let b=0;b<n;b++)s[a][b]=(a<b?1:a>b?-1:0);
 for(let a=0;a<n;a++)if(a!==i){s[a][i]*=-1;s[i][a]*=-1;}
 ok(H(mask(s))===2+(2**i-1)*(2**(n-i-1)-1),'exponential counts on circle-topology family');
}
console.log('Paley extremizer, topology-family counts, and equal-volume counterexample verified.');
