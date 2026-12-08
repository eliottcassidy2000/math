'use strict';
const near=(x,y,m)=>{if(Math.abs(x-y)>1e-7*Math.max(1,Math.abs(x),Math.abs(y)))throw Error(m);};
const R=n=>Array.from({length:n},(_,i)=>i),sum=a=>a.reduce((s,x)=>s+x,0);
const norm=z=>z[0]*z[0]+z[1]*z[1], add=(z,w)=>[z[0]+w[0],z[1]+w[1]],sub=(z,w)=>[z[0]-w[0],z[1]-w[1]],sc=(z,s)=>[z[0]*s,z[1]*s];
const mean=a=>sc(a.reduce(add,[0,0]),1/a.length);
function check(A){
 const L=A.length, mu=mean(A), V=sum(A.map(x=>norm(sub(x,mu))));let E=0,small=0,hyp=0,complete=0;
 for(let h=1;h<L;h*=2)for(let i=0;i<L;i+=2*h){
   const d=sub(mean(A.slice(i+h,i+2*h)),mean(A.slice(i,i+h)));
   let tent=[0,0];for(let k=1;k<2*h;k++)tent=add(tent,sc(sub(A[i+k],A[i+k-1]),Math.min(k,2*h-k)));
   near(norm(tent)/(2*h),h/2*norm(d),'tent coefficient');E+=norm(tent)/(2*h);if(h<=Math.sqrt(L/2))small+=norm(tent)/(2*h);
 }
 for(let i=0;i<L;i++){
  for(let k=1;k<L;k*=2)if(!(i&k))hyp+=norm(sub(A[i],A[i+k]));
  for(let j=i+1;j<L;j++)complete+=norm(sub(A[i],A[j]));
 }
 near(V,E,'Haar norm');near(complete,L*V,'complete weighted edges');if(hyp<2*V-1e-7||hyp>2*Math.log2(L)*V+1e-7)throw Error('cube norm');return [V,small,hyp];
}
for(let j=1;j<=7;j++)check(R(2**j).map(i=>[i%7+Math.min(2,i),i%11-((i>>2)&1)]));
function mangoldt(n){for(let p=2;p<=n;p++)if(n%p===0){let x=n;while(x%p===0)x/=p;return x===1?Math.log(p):0;}return 0;}
const X=64, unit=[1,3,5,7], sign=[[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]];
const T=unit.map(a=>sum(R(2*X-1).map(i=>{const n=X+i+1,k=i+1;return Math.min(k,2*X-k)*((n%8===a?mangoldt(n):0)-1/4);})));
near(sum(sign.map(f=>sum(f.map((v,i)=>v*T[i]))**2)),4*sum(T.map(v=>v*v)),'character Parseval');
let A=[],z=0;for(let n=1;n<3*X;n++){let i=unit.indexOf(n%8);z+=i<0?0:sign[1][i]*mangoldt(n);if(n>=X)A.push([z,0]);}
console.log('Haar and cube replay on the primitive mod-4 rail',check(A));
