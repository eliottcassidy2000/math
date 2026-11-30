'use strict';
const A=require('node:assert/strict');
function hp(a){let n=a.length,N=1<<n,d=new Float64Array(N*n);for(let j=0;j<n;j++)d[(1<<j)*n+j]=1;for(let s=1;s<N;s++)for(let t=s;t;t&=t-1){let j=31-Math.clz32(t&-t),x=d[s*n+j];if(x)for(let u=a[j]&~s;u;u&=u-1){let k=31-Math.clz32(u&-u);d[(s|(1<<k))*n+k]+=x;}}let h=0;for(let j=0;j<n;j++)h+=d[(N-1)*n+j];return h;}

const R=n=>Array.from({length:n},(_,i)=>i);
function board(m,Q,completion=false){
 let A=R(m+2).map(()=>0);A[m+1]=1;
 for(let i=1;i<=m;i++){for(let j=i+1;j<=m+1;j++)A[i]|=1<<j;
 if(Q>>(i-1)&1)A[0]|=1<<i;else if(completion)A[i]|=1;}
 return A;
}
const w=d=>d===1?2:2**(d-1);
function cut(m,O){let z=1;for(let i=0;i<m;i++)if(O>>i&1)for(let j=i+1;j<=m;j++)if(!(O>>j&1))z+=w(j-i);return z;}
function val(m,Q){return 1+(Q&1)+R(m).reduce((z,i)=>z+((Q>>i&1)*2**(m-1-i)),0);}
function best(m,Q){
 let n=(1<<m)-1,b=Infinity;
 for(let S=n^Q;;S=(S-1)&(n^Q)){let j=cut(m,Q|S);if(j<b)b=j;if(!S)break;}return b;
}
let count=0;for(let m=1;m<=8;m++)for(let Q=0;Q<1<<m;Q++){
 let h=val(m,Q);A.equal(hp(board(m,Q)),h);
 A.equal(hp(board(m,Q,true)),cut(m,Q));
 if(Q!==0&&Q!==((1<<m)-1))A(best(m,Q)>h);count++;
}
for(let m=3;m<=12;m++){let Q=1|(1<<(m-1)),low=val(m,Q);
 A.equal(best(m,Q),low+R(m-2).reduce((z,i)=>z+Math.min(w(i+1),w(m-i-1)),0));}
let checks=[[7,9],[21,27],[23,27],[24,27],[25,33],[26,33],[36,45]];
for(let [h,b] of checks){
 let m=2+Math.floor(Math.log2(h-1)),Q=R(m).reduce((x,j)=>x|(((h-1)>>(m-1-j)&1)<<j),0);
 A.equal(hp(board(m,Q)),h);A.equal(best(m,Q),b);
}
console.log(count+' relaxed inverse and exact cut checks; sharp gap formula through m=12.');
function rev(n,z){let p=R(n).map(()=>0),k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++){if(z>>k&1)p[j]|=1<<i;else p[i]|=1<<j;}return p;}
const x=rev(6,73),y=rev(6,8233);
const det=(Z)=>{
 let A=Z.map(r=>[...r]),d=1n,sgn=1n;
 for(let k=0;k<A.length-1;k++){let j=A.findIndex((r,i)=>i>=k&&r[k]);if(j<0)return 0n;
  if(j!==k){[A[j],A[k]]=[A[k],A[j]];sgn=-sgn;}
  for(let i=k+1;i<A.length;i++)for(let j=k+1;j<A.length;j++)A[i][j]=(A[k][k]*A[i][j]-A[i][k]*A[k][j])/d;
  d=A[k][k];for(let i=k+1;i<A.length;i++)A[i][k]=0n;
 }return sgn*A.at(-1).at(-1);
};
function den(A,u,L){return det(A.map((r,i)=>R(A.length).map(j=>BigInt(i===j)-u*BigInt(((r>>j)&1)||((i===j)&&((L>>i)&1))))));}
for(let u=-3n;u<=3n;u++){
 let d=1n-4n*u**3n-3n*u**4n-2n*u**5n;A.equal(den(x,u,0),d);A.equal(den(y,u,0),d);
 for(let s of [1,4,5])A.equal(den(y,u,s)-den(x,u,s),s===5?-(u**5n):0n);
}
for(let s of [0,1,4,5]){
 let X=x.map((r,i)=>r|((s>>i&1)<<i)),Y=y.map((r,i)=>r|((s>>i&1)<<i));
 A.equal(hp(X),13);A.equal(hp(Y),17);
}
console.log('36-cell example: unmarked and both one-loop contrasts vanish, joint contrast is −u^5, heights unchanged.');
