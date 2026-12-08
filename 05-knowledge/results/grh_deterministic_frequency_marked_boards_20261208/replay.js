// Synthetic spectrum; testing the filter algebra, not evaluating Dirichlet zeros.
const h=Math.log(2), a=.12, g=Math.PI/h, c=.02, sigma0=.4;
const add=([a,b],[c,d])=>[a+c,b+d], mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const exp=([a,b])=>[Math.exp(a)*Math.cos(b),Math.exp(a)*Math.sin(b)];
const scl=(x,[a,b])=>[x*a,x*b], norm=([a,b])=>Math.hypot(a,b);
const l1=[a,-g],l2=[a,g];
const b2=scl(-1,exp(scl(sigma0*sigma0/2,add(mul(l1,l1),scl(-1,mul(l2,l2))))));
function term(l,b,t,v,eta){const x=add(l,[0,-eta]);return mul(b,exp(add(scl(t,l),scl(v/2,mul(x,x)))));}
for(const j of [8,32,128]){
 const t=h*j;
 const old=add(term(l1,[1,0],t,sigma0**2,0),term(l2,b2,t,sigma0**2,0));
 if(norm(old)>1e-10*Math.exp(a*t))throw Error('old alias not reproduced');
 const now=add(term(l1,[1,0],t,c*t,g),term(l2,b2,t,c*t,g));
 const top=term(l2,b2,t,c*t,g);
 if(Math.abs(Math.log(norm(top))/t-(a+c*a*a/2))>1e-12)throw Error('wrong top exponent');
 if(j===128&&Math.abs(norm(now)/norm(top)-1)>1e-12)throw Error('new filter failed');
 console.log({j,fixedWidthRelative:norm(old)/Math.exp(a*t),growingFilterRelative:norm(now)/norm(top)});
}
for(const e of [.05,.2,.9]){
 const cv=e*e/16,b=e;
 if(.5+cv/8-(b-cv/2)**2/(2*cv)>-1)throw Error('tail parameter');
}
