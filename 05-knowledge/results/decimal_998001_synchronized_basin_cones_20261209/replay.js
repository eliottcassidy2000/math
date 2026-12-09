
const A=(b,m)=>{if(!b)throw Error(m)},abs=x=>x<0n?-x:x,mod=(x,m)=>(x%m+m)%m,gcd=(x,y)=>y?gcd(y,x%y):abs(x);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],mul=(t,a)=>[t*a[0],t*a[1]],sub=(a,b)=>add(a,mul(-1n,b)),det=(a,b)=>a[0]*b[1]-a[1]*b[0];
const F=(n,e=3)=>[...String(n)].reduce((a,b)=>a+BigInt(b)**BigInt(e),0n);
const W=e=>300n*Array.from({length:10},(_,i)=>BigInt(i)**BigInt(e)).reduce((x,y)=>x+y,0n);
const S=e=>W(e)-F(998n,e),T=e=>998n*W(e)+1n,v=(u,e=3,f=e)=>[F(BigInt(u)*S(e),e),F(BigInt(u)*T(f),f)];
const L=v(4),H=v(53),Z=v(5),D=det(H,L),J=D/3n,tH=det(Z,L)/3n,tL=det(H,Z)/3n;
A(D===471984n&&J===157328n&&tH===67859n&&tL===102816n,"cone data");
A(mod(tH*137227n,J)===1n && mod(5n*J-53n*tH-4n*tL,9n)===3n,"trade");
function represent(x){
 const z=mod((det(x,L)/3n)*137227n,J),y=sub(x,mul(z,Z));
 A(det(y,L)%D===0n&&det(H,y)%D===0n,"index-three lattice");
 return [det(y,L)/D,det(H,y)/D,z];
}
function selector(R,U,m,r){
 let sm=1n,cm=m;for(const p of [2n,5n])while(cm%p===0n){cm/=p;sm*=p;}
 const q0=mod(r,sm),guard=[0n,1n,245n][Number(mod(U-R,3n))];
 const base=[F(S(3)*q0),F(T(3)*q0+guard)];
 let R2=R,U2=U;
 while(5n*R2<2n*U2)R2*=10n; while(R2>4n*U2)U2*=10n;
 const reserve=add(mul(2n*J,Z),mul(cm-1n,L));
 for(let k0=0;k0<50;k0++,R2*=10n,U2*=10n){
  const [h,l,z]=represent(sub(sub([R2,U2],base),reserve));
  if(h<0n||l<0n)continue;
  let h0=h,l0=l+cm-1n,z0=z+2n*J,q=q0+53n*h0+4n*l0+5n*z0;
  const g=gcd(9n,cm);
  let t=0n;while(mod(q-r,g)!==0n&&t<2n){t++;h0+=tH;l0+=tL;z0-=J;q+=53n*tH+4n*tL-5n*J;}
  A(mod(q-r,g)===0n&&z0>=0n,"optional phase guard");
  let k=0n;while(mod(q+36n*k-r,cm)!==0n&&k<cm-1n)k++;
  A(mod(q+36n*k-r,cm)===0n&&k<=l0,"shift register");
  const rr=add(base,add(add(mul(h0,H),mul(l0,L)),mul(z0,Z)));
  A(rr[0]===R2&&rr[1]===U2,"target exact");
  return {h:h0,l:l0,z:z0,shifted:k,guard,R2,U2};
 }
 throw Error("bad convergence");
}
const cycles=[1n,55n,136n,153n,160n,370n,371n,407n,919n];
for(const R of cycles)for(const U of cycles){
 selector(R,U,1n,0n);
 for(const m of [9n,40n,63n,135n,111n,999n,1000n])selector(R,U,m,m%3n===0n?m+R:m+19n);
}
function minmax(e,f){
 let lo=null,hi=null,bank=[],idx=0n;
 for(let u=1;u<=1000;u++){
  const z=[u,v(u,e,f)];
  if(!lo||det(z[1],lo[1])<0n)lo=z;
  if(!hi||det(z[1],hi[1])>0n)hi=z;
  const d=bank.reduce((g,t)=>gcd(g,det(t[1],z[1])),idx);
  if(!bank.length||d!==idx){idx=d;bank.push(z);}
 }
 A(det(hi[1],mul(10n,lo[1]))>=0n,"positive cone"); 
 A(hi[1][0]*lo[1][1]>10n*lo[1][0]*hi[1][1],"factor-ten cone");
 A(idx===(e%2&&f%2?3n:1n),"minimal lattice");
 return [e,f,lo[0],hi[0],bank.map(x=>x[0])];
}
const atlas=[];for(let e=2;e<=8;e++)for(let f=2;f<=8;f++)atlas.push(minmax(e,f));
console.log(JSON.stringify({cyclePairs:81,APTests:81*7,atlas}));
