'use strict';
const ck=(x,s)=>{if(!x)throw Error(s);};const eq=(a,b,s)=>ck(JSON.stringify(a)===JSON.stringify(b),s);
const comp=u=>[...u].reverse().map(x=>x==='A'?'B':'A').join('');
const a=(u,t)=>[...u].reduce((z,x,i)=>z+(x==='A'?t**(u.length-1-i):0),0);
const b=(u,t)=>[...u].reduce((z,x,i)=>z+(x==='B'?t**i:0),0);
function C(u,t){let s=0;for(let i=0;i<u.length;i++)if(u[i]==='A')for(let j=i+1;j<u.length;j++)if(u[j]==='B')s+=t**(j-i-1);return s;}
const H=u=>1+C(u,2)+C(u,0), Q=u=>2**(u.length+1)+2**(u.length-1)*(C(u,1.5)+C(u,.5));
function dp(u){
 const n=u.length+1,F=(1<<n)-1,A=Array(n).fill(0),d=new Float64Array((F+1)*n),h=new Float64Array(F+1);
 h[0]=1;
 for(let i=0;i<n-1;i++){for(let j=i+1;j<n-1;j++)A[i]|=1<<j;if(u[i]==='A')A[n-1]|=1<<i;else A[i]|=1<<(n-1);}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let S=1;S<=F;S++)for(let i=0;i<n;i++){const z=d[S*n+i];h[S]+=z;if(!z)continue;for(let j=0;j<n;j++)if((A[i]>>j&1)&&!(S>>j&1))d[(S|1<<j)*n+j]+=z;}
 return [h[F],h.reduce((s,x,i)=>s+x*h[F^i],0)];
}
for(const u of ['A','AB','ABB','AABA']){
 const w=comp(u);
 for(const v of ['BB','BAAB','BAAAB','BAAAAB','ABB']){
  const p=u+'AB'+v+'BA'+w,m=u+'BA'+v+'AB'+w;
  for(const t of [0,.5,1,1.5,2,3]){
   eq(C(p,t)-C(m,t),(t-1)*(b(v,t)-a(v,t)),'mixed compensation');
   eq(a(p,t)+b(p,t),a(m,t)+b(m,t),'symmetric readout');
  }
  ck(H(p)-H(m)!==2||Q(p)!==Q(m),'two-cover obstruction');
 }
 for(const w2 of [u+'ABBBBA'+w,u+'BABBAB'+w])eq(dp(w2),[H(w2),Q(w2)],'physical subset DP');
}
for(let n=4;n<=10;n++){
 let best=Infinity;
 for(let r=0;r<2**n;r++){
  const u=r.toString(2).padStart(n,'0').replaceAll('0','A').replaceAll('1','B');if(u[0]!=='A'||u.at(-1)!=='B')continue;
  for(let i=0;i<n-1;i++)if(u.slice(i,i+2)==='BA')best=Math.min(best,(H(u.slice(0,i)+'AB'+u.slice(i+2))-H(u))/2);
 }
 const f=n=>n<2?0:2**(n-2);eq(best,1+f(Math.floor((n-2)/2))+f(Math.ceil((n-2)/2)),'sharp minimum');
}
for(let r=0;r<3;r++){
 const E=[],O=[];
 for(let x=0;x<8;x++){const w=x.toString(2).padStart(3,'0');(w.split('1').length%2?E:O).push(w.slice(0,r)+w.slice(r+1));}
 eq(E.sort(),O.sort(),'matching marginals');
}
console.log('Strong tournament subset DP, signed repair and sharp single-switch gaps pass.');