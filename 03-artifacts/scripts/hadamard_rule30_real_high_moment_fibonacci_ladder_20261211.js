// Numerical illustration only; the companion note proves the asymptotics.
const phi=(1+Math.sqrt(5))/2,A=phi/Math.sqrt(5);
function g(s,t){
 const E=[0,0,0,0];
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  const C=A*phi**(-2*a-b),k=2*a+b;
  let e=t*((a===1&&b===0?0:1/phi)**s-C**s);
  for(let l=1;l<=160;l++){
   const q=l+2-k;
   const d=q===0?-1:Math.expm1(s*Math.log1p(-((-1)**q)*phi**(-2*q)));
   e+=t**(l+1)*C**s*d;
  }
  E[a*2+b]=e;
 }
 const [e,f,g,h]=E,xx=phi**(-2*s),yy=phi**(-s);
 const den=(1-e)*(1-h)-f*g;
 return (e*(1-h)+f*g+f*xx+yy*(g+(1-e)*xx))/den;
}
for(const s of [16,20.5,24,28.5,36,44.5,60,80,120,200,400]){
 let t=1; for(let i=0;i<12;i++)t=1/(1+A**s*(1+g(s,t)));
 const d=g(s,t), m=j=>A*(1+phi**(-4*j-2));
 console.log({s,d,r1:d/m(1)**s,r2:(d-m(1)**s)/m(2)**s});
}
