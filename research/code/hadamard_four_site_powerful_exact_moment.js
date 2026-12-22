function mul(a,b,p){return [a[0]*b[0]+p*a[1]*b[1],a[0]*b[1]+a[1]*b[0]]}
function add(a,b){return [a[0]+b[0],a[1]+b[1]]}
function scale(a,c){return [a[0]*c,a[1]*c]}
function qp(t,p){return t%2?[0n,p**BigInt((t-1)/2)]:[p**BigInt(t/2),0n]}
function exactCheck(p,a,h,d,D,k,m){
 
 let P=BigInt(p),S=[0n,0n];
 for(let x=0;x<m;x++){
  let z=[1n,0n];for(let offset of a){let y=(x+offset)%m,t=y===0?k:v(y,p),w;
   if(t===k&&k===1)w=[2n*P-1n,1n];
   else if(t===k)w=scale(add(qp(t,P),qp(t-1,P)),P);
   else w=t<2?[P,0n]:scale(qp(t,P),P);
   z=mul(z,w,P);
  }S=add(S,z);
 }
 let E=[P*P+P+BigInt(D)*(P*P-P),4n*P],F;
 if(h>=2)F=add(mul(qp(2*h+d,P),E,P),[-(P**3n)+P*P-1n,0n]);
 else {
  F=[P*P,0n];let groups=new Map;
  for(let x of a){let r=x%(p*p),s=groups.get(r)||[];s.push(x);groups.set(r,s)}
  for(let s of groups.values()){
   let f;
   if(s.length===1)f=[P*P+P-1n,1n];
   else if(s.length===2){let j=BigInt(v(s[0]-s[1],p));f=[j*P*P-(j-2n)*P-1n,2n*P]}
   else if(s.length===3){let vs=[v(s[0]-s[1],p),v(s[0]-s[2],p),v(s[1]-s[2],p)],t=Math.min(...vs),d=BigInt(Math.max(...vs)-t);
    f=add(mul(qp(t,P),[P*P+P+d*(P*P-P),4n*P],P),[-1n,-P*P]);
   }else throw Error("bad p² partition");
   F=add(F,add(f,[-P*P,0n]));
  }
 }
 if(String(S)!==String(scale(F,BigInt(m)*P*P)))throw Error("exact mismatch");
}
function v(n,p){if(n===0)throw Error("zero");n=Math.abs(n);let k=0;while(n%p===0){n/=p;k++;}return k}
function local(p,a){let vs=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)vs.push(v(a[i]-a[j],p));
 let h=Math.min(...vs),d=0;
 for(let i=0;i<4;i++){let z=[];for(let j=0;j<4;j++)if(j!==i)z.push(a[j]);d=Math.max(d,Math.min(v(z[0]-z[1],p),v(z[0]-z[2],p),v(z[1]-z[2],p))-h)}
 let D=vs.reduce((x,y)=>x+y,0)-6*h-3*d;
 let k=Math.max(...vs)+1,m=p**k,q=Math.sqrt(p),M=1+1/p+1/p**1.5-1/p**2;
 let J=0,J0=0;for(let x=0;x<m;x++){let w=1,w0=1;for(let z of a){let y=(x+z)%m,t=y===0?k:v(y,p);let z0=q**t,z1=t<2?1:z0;if(t===k){if(k===1){z1=p*(M-(1-1/p));}else z1=z0+q**(t-1);z0=z0+q**(t-1)}w*=z1;w0*=z0;}J+=w;J0+=w0;}
 J/=m;J0/=m;exactCheck(p,a,h,d,D,k,m);let E=h+d/2,calc=null;
 if(D===0){
  if(h>=2)calc=p**E*(1+4/q+1/p)-p+1-p**-2;
  else if(h+d>=2)calc=q**(h+d)*(1+4/q+1/p)-q-p**-2+M-1;
  else calc=1+4*(M-1);
  if(Math.abs(J/calc-1)>1e-9)throw Error(JSON.stringify({p,a,h,d,D,J,calc}));
 }
 let bound=p**E*((1+4/q)/(1-1/q)+D);
 if(J0>bound*(1+1e-9))throw Error("shell bound");
 return {h,d,D,J,calc,E,budget:vs.reduce((x,y)=>x+y,0)/6,ratio:J/(M**4*p**(vs.reduce((x,y)=>x+y,0)/6))};
}
let count=0,balanced=0,triple=0,other=0,max={};
for(let p of [2,3,5,7,11]){
 let samples=[];
 for(let h=0;h<=3;h++){
   let g=p**h;if(p>=5)samples.push([0,g,2*g,3*g]);if(h<=2){samples.push([0,g*p,g,g+g*p*p]);samples.push([0,g,g+g*p,g+g*p+g*p*p]);}
   if(p>=3)for(let d=1;d<=4-h;d++)samples.push([0,g,g+p**(h+d),g+2*p**(h+d)]);
 }
 let seed=43;for(let i=0;i<100;i++){let a=new Set();while(a.size<4){seed=(Math.imul(seed,1664525)+1013904223)>>>0;a.add(seed%200)}samples.push([...a]);}
 for(let a of samples){let z=local(p,a);count++;if(z.D===0&&z.h>=2)balanced++;else if(z.D===0&&z.h+z.d>=2)triple++;else other++;max[p]=Math.max(max[p]||0,z.ratio);}
}
console.log({count,balanced,triple,other,max});
for(let p of [2,3]){
 let g=p*p,lo=[0,g*p,g,g+g*p**(p===2?4:3)],
 hi=p===2?[0,g,g+g*p,g+g*p+g*p*p]:[0,g,g+g*p,g+2*g*p];
 let L=local(p,lo),H=local(p,hi);
 if(L.E!==2||H.E!==2.5||L.D-H.D!==4||Math.abs(L.J/H.J-1)>1e-10||Math.abs(6*(L.budget-H.budget)-1)>1e-10)throw Error("collision");
 console.log({p,lo,hi,L,H});
}