// Numeric replay of exact finite identities with integer sample scores.
function test(p){
 const L=Math.ceil(Math.log2(p));
 const S=(k,dy)=>Array.from({length:dy?L:1},(_,j)=>4*Math.sin(Math.PI*(2**j*k%p)/p)**2).reduce((a,b)=>a+b,0);
 const reciprocal=dy=>Array.from({length:p-1},(_,i)=>1/S(i+1,dy)).reduce((a,b)=>a+b,0);
 const old=p*reciprocal(false),fresh=p*reciprocal(true);
 if(Math.abs(old-p*(p*p-1)/12)>1e-5*old)throw Error('cycle constant');
 const a=Array.from({length:p},(_,j)=>j===0?0:j*j%29-7),sum=a.reduce((x,y)=>x+y,0);
 const E=Array.from({length:p},(_,x)=>Array.from({length:L},(_,j)=>(a[(x+2**j)%p]-a[x])**2).reduce((a,b)=>a+b,0)).reduce((a,b)=>a+b,0);
 if(sum*sum>fresh*E)throw Error('pinned Poincare');
 const Sfreq=Array.from({length:p},(_,k)=>a.reduce(([u,v],c,j)=>[u+c*Math.cos(2*Math.PI*k*j/p),v+c*Math.sin(2*Math.PI*k*j/p)],[0,0]));
 const anchor=Sfreq.slice(1).reduce((s,[u])=>s-u,0);
 if(Math.abs(anchor-sum)>1e-7)throw Error('additive anchor');
 for(const slope of [1,2,3])for(let h=0;h<p;h++)if(p%slope!==0){let total=0;for(let k=1;k<p;k++)for(let j=0;j<p;j++)total-=a[j]*Math.cos(2*Math.PI*k*((slope*j+h)-h)/p);if(Math.abs(total-sum)>1e-6)throw Error('moving anchor');}
 console.log({p,L,cycleConstant:old,dyadicConstant:fresh,normalized:fresh*L/p**2});
}
for(const p of [7,19,37,101,251])test(p);
