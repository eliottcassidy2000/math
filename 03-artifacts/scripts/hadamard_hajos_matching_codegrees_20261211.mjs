function* parts(m,hi=m){if(m===0){yield [];return;}for(let i=Math.min(m,hi);i>=1;i--)for(const t of parts(m-i,i))yield [i,...t];}
function mate(p){let a=[],b=0;for(const k of p){for(let j=0;j<k;j++){const x=2*(b+j)+1,y=2*(b+(j+1)%k);a[x]=y;a[y]=x;}b+=k;}return a;}
function ham(a,b){let i=0,j=0;do{i=a[b[i]];j++;}while(i!==0);return j*2===a.length;}
function census(m){
 const base=mate(Array(m).fill(1)),R=[];
 let a=new Uint8Array(2*m);
 function rec(mask){if(!mask){if(ham(base,a))R.push(a.slice());return;}
  const i=31-Math.clz32(mask&-mask);mask^=1<<i;
  for(let u=mask;u;u&=u-1){const j=31-Math.clz32(u&-u);a[i]=j;a[j]=i;rec(mask^(1<<j));}
 }
 rec((1<<(2*m))-1);
 return [...parts(m)].filter(p=>p[0]>1).map(p=>[p.join("."),R.reduce((s,r)=>s+ham(mate(p),r),0)]).sort((a,b)=>b[1]-a[1]);
}
function check(x){if(!x)throw Error('failed');}
for(let m=3;m<=7;m++){
 const a=census(m),D=2**(m-1)*Array.from({length:m-1},(_,j)=>j+1).reduce((a,b)=>a*b,1);
 check(a[0][1]===D/2);
 check(a.slice(0,2).every(([p,z])=>p.split('.')[0]==='2'||p.split('.')[0]==='3'));
 for(const [p,z] of a){
  const r=p.split('.').filter(j=>j!=='1').reduce((sum,j)=>sum+Number(j),0);
  const rho=1/(2*m-2),b=r===2?2*rho:r*rho-r*(r-1)/2*rho/(2*m-4);
  check(z<=D*(1-b)+1e-8);
 }
 console.log({m,profiles:a.length,commonMaximum:a[0][1]});
}