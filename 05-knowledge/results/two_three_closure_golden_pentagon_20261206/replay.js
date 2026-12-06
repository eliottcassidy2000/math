'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
const eq=(a,b)=>ok(Math.abs(a-b)<1e-9*Math.max(1,Math.abs(b)),'expected '+b+', got '+a);
const M=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const tr=([a,b,c,d])=>a+d,I=[1,0,0,1],N=[0,0,1,0],K=e=>[1,0,e,1];
const k=.5, phi=(1+Math.sqrt(5))/2, L=2*Math.log(phi)/k;
const P=l=>[Math.cosh(k*l),Math.sinh(k*l)/k,k*Math.sinh(k*l),Math.cosh(k*l)];
const x=tr(P(L/5));
eq(x**5-5*x**3+5*x,3);
eq(tr([.1,.11,.16,.24,.39].map(t=>P(t*L)).reduce(M,I)),3);
function product(y,z){return tr([P(L-z),K(y),P(z),K(.19)].reduce(M,I));}
for(let i=1;i<=20;i++){
 const s=L*i/21;
 eq(tr([P(L-s),N,P(s)].reduce(M,I)),P(L)[1]);
 const mixed=tr([P(L-s),N,P(s),N].reduce(M,I));
 eq(mixed,(Math.cosh(k*L)-Math.cosh(k*(L-2*s)))/(2*k*k));
 const t=(L-Math.acosh(Math.cosh(k*L)-2*k*k*mixed)/k)/2;
 eq(t,Math.min(s,L-s));
 eq((product(.23,s)-product(0,s))/ .23-P(L)[1],.19*mixed);
}
const amp=.71,D=6.2;
const Rplus=(amp-amp)/D,Rminus=(amp+amp)/D;
eq(D*(Rplus+Rminus)/2,amp);eq(D*(Rplus-Rminus)/2,-amp);
for(let j=1;j<=50;j++){
 const l=[j/17,(64-j)/19,(2*j+1)/31];
 const a=l.map(z=>k/Math.tanh(k*z)),b=l.map(z=>k/Math.sinh(k*z));
 const S=a.reduce((x,y)=>x+y,0);
 for(let i=0;i<3;i++){
  const star=a[i]-b[i]**2/S, tri=b.reduce((z,y,j)=>z+(j===i?0:Math.hypot(k,y*b[i]/S)),0);
  ok(tri>star,'required diagonal adjustment');
 }
}
console.log('Golden trace, seam inverse, marked-loop recovery, and massive star–triangle defect checked.');
