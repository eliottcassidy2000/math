const add=([a,b],[c,d])=>[a+c,b+d],mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c];
const inv=([a,b])=>[a/(a*a+b*b),-b/(a*a+b*b)], abs=([a,b])=>Math.hypot(a,b);
const sub=(x,y)=>add(x,y.map(t=>-t));
for(const beta of [.2,.5,.8])for(const gamma of [2,14,30]){
 const r=[beta,gamma],w=mul(sub(r,[1,0]),inv(r)),v=add(w,inv(w));
 const one=inv(mul(r,sub([1,0],r)));
 if(abs(sub(v,sub([2,0],one)))>1e-12)throw Error('quartic coordinate');
 if((beta===.5)!==(Math.abs(abs(w)-1)<1e-12))throw Error('unit circle');
 if((beta===.5)!==(Math.abs(v[1])<1e-12))throw Error('reciprocal quadratic');
 console.log({beta,gamma,disc:-4*v[1]**2});
}
for(const X of [10,100,300])for(const u of [2,3,9]){
 const f=t=>(X-t)/Math.log(t),dx=.00001;
 const q=2/(u*Math.log(u)**2)+(X-u)/u**2*(1/Math.log(u)**2+2/Math.log(u)**3);
 const numeric=(f(u+dx)-2*f(u)+f(u-dx))/dx**2;
 if(Math.abs(numeric-q)>0.004)throw Error('kernel second derivative');
}
