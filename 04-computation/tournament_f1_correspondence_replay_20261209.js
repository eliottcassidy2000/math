"use strict";

function allH(R){let n=R.length,M=1<<n,A=new Float64Array(n*M),H=new Float64Array(M);H[0]=1;
 for(let v=0;v<n;v++)A[(1<<v)*n+v]=1;
 for(let m=1;m<M;m++)for(let i=0;i<n;i++){let w=A[m*n+i];if(w){H[m]+=w;for(let x=R[i]&~m;x;x&=x-1){let b=x&-x;A[(m|b)*n+31-Math.clz32(b)]+=w;}}}
 return H;}
const bit=x=>x.toString(2).replaceAll("0","").length;
function same(){
 for(let n=3;n<=6;n++){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 let M=new Map();
 for(let w=0;w<1<<E.length;w++){
  let R=Array(n).fill(0);E.forEach(([i,j],k)=>{if(w>>k&1)R[i]|=1<<j;else R[j]|=1<<i;});
  let sc=R.map(bit).sort((a,b)=>a-b).join(),h=allH(R).at(-1);
  if(M.has(sc)&&M.get(sc)[0]!==h)return [n,sc,M.get(sc),[h,R]];
  M.set(sc,[h,R]);
 }
 }
}

const assert=x=>{if(!x)throw Error("certificate failed");};
const rows=(n,f)=>Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&f(i,j)?1<<j:0).reduce((s,x)=>s+x,0));
const skew=R=>R.map((v,i)=>R.map((w,j)=>i===j?0:(v>>j&1)?1:-1));
const trans=A=>A[0].map((_,j)=>A.map(r=>r[j]));
const mat=(A,B)=>A.map(r=>B[0].map((_,j)=>r.reduce((s,x,k)=>s+x*B[k][j],0)));
const prod=(x,y)=>x.reduce((s,t,i)=>s+t*y[i],0);
function det(A){const n=A.length;if(!n)return 1;let s=0;for(let j=0;j<n;j++)s+=(j%2?-1:1)*A[0][j]*det(A.slice(1).map(a=>a.filter((_,k)=>k!==j)));return s;}
function gcd(a,b){a=Math.abs(a);b=Math.abs(b);while(b)[a,b]=[b,a%b];return a;}
function cayleyDen(S){
 let M=S.map((r,i)=>r.map((x,j)=>+(i===j)-x)),D=det(M),g=D;
 for(let i=0;i<M.length;i++)for(let j=0;j<M.length;j++)g=gcd(g,det(M.filter((_,k)=>k!==i).map(r=>r.filter((_,k)=>k!==j))));
 const e=D/g;return [D,e,e/gcd(e,2)];
}
const R5=rows(5,(i,j)=>[1,2].includes((j-i+5)%5)), S5=skew(R5);
assert(mat(S5,trans(S5))[0].join()==="4,1,-3,-3,1");
for(let p of [3,7,11,19]){
 const sq=new Set(Array.from({length:(p-1)/2},(_,i)=>(i+1)**2%p));
 const S=skew(rows(p,(i,j)=>sq.has((j-i+p)%p)));
 assert(mat(S,trans(S)).every((r,i)=>r.every((v,j)=>v===(i===j?p-1:-1))));
}

assert(cayleyDen(skew([4,1,2,7])).join()==="16,4,2");
assert(cayleyDen(skew(rows(3,(i,j)=>(j-i+3)%3===1))).join()==="4,2,1");
function grass(R,k){
 let P=Array(k*(R.length-k)+1).fill(0),F=(1<<R.length)-1;
 for(let S=0;S<=F;S++)if(bit(S)===k){
  let q=0;for(let i=0;i<R.length;i++)if(!(S>>i&1))q+=bit(R[i]&S);P[q]++;
 }
 return P;
}
function gaussian(n,k){
 if(k===0||k===n)return [1];
 let a=gaussian(n-1,k-1),b=gaussian(n-1,k),c=Array(k*(n-k)+1).fill(0);
 a.forEach((v,i)=>c[i+n-k]+=v);b.forEach((v,i)=>c[i]+=v);return c;
}
for(let n=1;n<=8;n++)for(let k=0;k<=n;k++)assert(grass(rows(n,(i,j)=>i<j),k).join()===gaussian(n,k).join());
const Ta=[24,5,1,6,14],Tb=[16,9,3,5,14];
assert(allH(Ta).at(-1)===11&&allH(Tb).at(-1)===15);
for(let k=0;k<=5;k++)assert(grass(Ta,k).join()===grass(Tb,k).join());
for(let m=1;m<=6;m++){
 const T=rows(4*m+1,(i,j)=>{
  if(i===0)return Math.floor((j-1)/m)%2===0;
  if(j===0)return Math.floor((i-1)/m)%2===1;
  let a=Math.floor((i-1)/m),b=Math.floor((j-1)/m);
  if(a%2===b%2)return i<j;
  return a%2===0?b===a+1:a!==b+1;
 });
 const H=Array.from({length:4*m},(_,i)=>Array.from({length:4*m},(_,j)=>{
  if(i===j)return 0;let p=i+1,q=j+1;
  const cyc=((T[0]>>p&1)&&(T[p]>>q&1)&&(T[q]&1))||((T[0]>>q&1)&&(T[q]>>p&1)&&(T[p]&1));
  return 1+2*Number(!!cyc);
 }));
 const u=Array(4*m).fill(1),w=u.map((x,i)=>i<2*m?1:-1);
 assert(H.every(r=>prod(r,u)===6*m-1));
 assert(H.every((r,i)=>prod(r,w)===(2*m-1)*w[i]));
}
// Compute the two determinants directly in the square-zero ring,
// then check the identity after clearing the unit denominator.
function markedCheck(R){
 const n=R.length,M=1<<n;
 function mul(A,B){let C=Array(M).fill(0);for(let a=0;a<M;a++)if(A[a])for(let b=0;b<M;b++)if(B[b]&&!(a&b))C[a|b]+=A[a]*B[b];return C;}
 function d(sgn){
  let D=Array(M).fill(0);function go(i,used,prodMask,s){
   if(i===n){D[prodMask]+=s;return;}
   for(let j=0;j<n;j++)if(!(used>>j&1)){
    const sign=bit(used>>>(j+1))%2?-1:1;
    if(i===j)go(i+1,used|(1<<j),prodMask,s*sign);
    else if(R[i]>>j&1)go(i+1,used|(1<<j),prodMask|(1<<i),s*sign*sgn);
   }
  }
  go(0,0,0,1);return D;
 }
 const h=allH(R);assert(mul(h,d(-1)).join()===mul(Array(M).fill(1),d(1)).join());
}
for(let n=1;n<=5;n++)for(let t=0;t<Math.min(63,1<<(n*(n-1)/2));t++){
 let e=0,R=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(t>>e++&1)R[i]|=1<<j;else R[j]|=1<<i;
 markedCheck(R);
}
markedCheck(Ta);markedCheck(Tb);


function drift(l,r){
 let paths=l**r+1, total=l**r*(-r)+r;
 for(let j=1;j<r;j++){let c=(l-1)*l**(r-j-1);paths+=c;total+=c*(2*j-r);}
 return [-total,2*paths];
}
{const [a,b]=drift(2,5),[c,d]=drift(3,2);assert(48*a===89*b&&3*c===2*d);}
console.log("Tournament Grassmannian, marked zeta, norm, and Hodge certificates passed.");
