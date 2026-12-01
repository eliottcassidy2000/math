"use strict";
function h(R) {
 const n=R.length, M=1<<n, d=new Uint32Array(M*n);
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++)if(d[m*n+i])
 for(let s=R[i]&~m;s;s&=s-1){let b=s&-s,j=31-Math.clz32(b);d[(m|b)*n+j]+=d[m*n+i];}
 return d.slice((M-1)*n).reduce((a,b)=>a+b,0);
}
function board(n,mask) {
 const a=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(j===i+1||(mask&1)){a[i]|=1<<j;}else{a[j]|=1<<i;}if(j!==i+1)mask>>=1;}return a;
}function* perms(a){if(!a.length){yield [];return;}for(let i=0;i<a.length;i++)for(let b of perms(a.filter((_,j)=>j!==i)))yield[a[i],...b];}
function key(A,p){if(p.length>10){let z=0n;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)z=2n*z+BigInt(A[p[i]]>>p[j]&1);return z;}let k=0;for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)k=2*k+(A[p[i]]>>p[j]&1);return k;}
function reflect(A){let n=A.length,R=Array(n).fill(0);for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&A[n-1-j]>>(n-1-i)&1)R[i]|=1<<j;return R;}
function converse(A){let n=A.length;return A.map((r,i)=>((1<<n)-1)^r^(1<<i));}
function degree(A){return A.map(x=>x.toString(2).replace(/0/g,"").length);}
function rem(A,v){let p=A.map((_,i)=>i).filter(i=>i!==v);return p.map(i=>p.reduce((z,j,k)=>z|((A[i]>>j&1)<<k),0));}
function cycleMasks(A,L){let out=[];for(let m=1;m<(1<<A.length);m++){let p=A.map((_,i)=>i).filter(i=>m>>i&1);if(p.length!==L)continue;
for(let a of perms(p.slice(1))){let w=[p[0],...a];if(w.every((x,i)=>A[x]>>w[(i+1)%L]&1))out.push(m);}}return out;}
function isStrong(A){let n=A.length;for(let test of [A,converse(A)]){let R=1;
for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(R>>i&1)R|=test[i];if(R!==(1<<n)-1)return false;}return true;}

function isModule(A,S){
 const n=A.length;
 for(let i=0;i<n;i++)if(!(S>>i&1)){let k=A[i]&S;if(k&&k!==S)return false;}return true;
}
function isPrime(A){
 let F=(1<<A.length)-1;
 for(let s=1;s<F;s++)if((s&(s-1))&&isModule(A,s))return false;
 return true;
}
function autKey(A){
 const ds=degree(A),V=[...Array(A.length).keys()].sort((a,b)=>ds[a]-ds[b]);
 const blocks=[];for(const a of V){if(blocks.length&&ds[blocks.at(-1)[0]]===ds[a])blocks.at(-1).push(a);else blocks.push([a]);}
 let best=Infinity,mult=0;
 function walk(i,p){if(i===blocks.length){let x=key(A,p);if(x<best){best=x;mult=1;}else if(x===best)mult++;return;}
 for(let q of perms(blocks[i]))walk(i+1,p.concat(q));}
 walk(0,[]);return [best,mult];
}
function cat(n){
 let all=new Map();
 for(let m=0;m<2**((n-1)*(n-2)/2);m++){
 const A=board(n,m),[k,aut]=autKey(A);if(!all.has(k))all.set(k,{A,aut});
 }
 const R=[...all.values()],P=R.filter(x=>isPrime(x.A)),spectrum=[...new Set(P.map(x=>h(x.A)))].sort((a,b)=>a-b),aut={};
 for(let p of P)aut[p.aut]=(aut[p.aut]??0)+1;
 return {n,all:R.length,strong:R.filter(x=>isStrong(x.A)).length,prime:P.length,aut,spectrum};
}
function req(x){if(!x)throw Error("failed check");}
function eq(a,b){req(JSON.stringify(a)===JSON.stringify(b));}
function tree(A){
 const n=A.length,F=(1<<n)-1;if(n===1)return {factor:1,root:"leaf"};
 const ms=[];for(let s=1;s<=F;s++)if(isModule(A,s))ms.push(s);
 const ss=ms.filter(a=>a!==F&&ms.every(b=>!(a&b)||!(a&~b)||!(b&~a)));
 const top=ss.filter(a=>!ss.some(b=>a!==b&&!(a&~b)));
 const p=top.map(s=>Math.clz32(s&-s)^31);
 const sub=P=>P.map(i=>P.reduce((r,j,k)=>r|((A[i]>>j&1)<<k),0));
 const Q=sub(p),linear=!cycleMasks(Q,3).length;
 const kids=top.map(s=>tree(sub(A.map((_,i)=>i).filter(i=>s>>i&1))));
 const fact=k=>k<2?1:k*fact(k-1);
 return {factor:(linear?fact(top.length):2)*kids.reduce((c,v)=>c*v.factor,1),
         root:linear?"linear":"prime",blocks:top.map(s=>A.map((_,i)=>i).filter(i=>s>>i&1))};
}
function cycleID(A){
 const n=A.length;let c=0,k=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)for(let w=v+1;w<n;w++){
  if(((A[u]>>v&1)===(A[v]>>w&1))&&((A[v]>>w&1)===(A[w]>>u&1)))c|=1<<k;
  k++;
 }
 return c;
}
function allBoard(n,x){
 let A=Array(n).fill(0),j=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  if(x>>j&1)A[u]|=1<<v;else A[v]|=1<<u;j++;
 }return A;
}
for(let n=2;n<=5;n++){
 const F=new Map();
 for(let x=0;x<2**(n*(n-1)/2);x++){
  const A=allBoard(n,x),c=cycleID(A),H=h(A);
  if(!F.has(c))F.set(c,{A,H,count:1});else{let q=F.get(c);req(H===q.H);q.count++;}
 }
 for(const {A,count} of F.values())req(tree(A).factor===count);
}
const nineA=[6,4,8,19,7],nineB=[2,4,9,19,7],thirteen=[10,4,9,18,7];
eq(tree(nineA).blocks,[[2],[3],[0,1,4]]);
req(!isPrime(nineA)&&isPrime(nineB)&&isPrime(thirteen));
const regular=[6,12,24,17,3];
const U=[0,0,0,0,0];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 if(i%2===0&&j%2===0)U[j]|=1<<i;else U[i]|=1<<j;
}req(autKey(U)[0]===autKey(thirteen)[0]);
req(h(regular)===15&&isPrime(regular));
function W(m){
 const A=Array(2*m+1).fill(0);
 for(let i=0;i<2*m;i++){
  for(let j=i+1;j<2*m;j++)A[i]|=1<<j;
  if(i%2===0)A[2*m]|=1<<i;else A[i]|=1<<(2*m);
 }return A;
}
function blue(A,alpha){
 let r=0,close=0;function f(P,R){
  if(!R){
   if(P.every((v,i)=>v===alpha[P.at(-i-1)]))r++;
   if(A[P.at(-1)]>>P[0]&1)close++;return;
  }
  let S=P.length?R&A[P.at(-1)]:R;
  for(;S;S&=S-1){let b=S&-S;f([...P,31-Math.clz32(b)],R^b);}
 } f([], (1<<A.length)-1);return [r,close];
}
req(autKey(W(2))[0]===autKey(nineB)[0]);
for(let m=2;m<=6;m++){
 const A=W(m),alpha=A.map((_,i)=>i===2*m?i:2*m-1-i);
 req(isPrime(A)&&autKey(A)[1]===1&&h(A)===(4**(m+1)+6*m+5)/9);
 eq(blue(A,alpha),[(2**(m+1)+(-1)**m)/3,2*m+1]);
}
for(let k=1;k<=10;k++){
 const A=Array(k+2).fill(0);for(let i=0;i<k;i++){for(let j=i+1;j<k;j++)A[i]|=1<<j;A[i]|=1<<k;}
 A[k]|=1<<(k+1);A[k+1]=(1<<k)-1;
 const alpha=A.map((_,i)=>i<k?k-1-i:i===k?k+1:k);
 if(k>=2)eq(blue(A,alpha),[1+(k%2===0?2**(k/2):0),k+2]);
 req(h(A)===2**k+1);
}
const B=[10,12,9,0], mk=(flip)=>[...(flip?converse(B):B),...B.map(x=>x<<4),...B.map(x=>x<<8)].map((r,i)=>r|(i<4?240:i<8?3840:15));
const A1=mk(false),A2=mk(true);
req(h(A1)===462915&&h(A2)===462915&&autKey(A1)[1]===81&&autKey(A2)[1]===27);
eq(cycleMasks(A1,3),cycleMasks(A2,3));
const report=[3,4,5,6,7].map(cat);
eq(report.map(r=>r.prime),[1,0,3,15,197]);
console.log({report:report.map(({spectrum,...r})=>r),autExample:[h(A1),h(A1)/81,h(A2)/27],nines:[tree(nineA),tree(nineB)]});
