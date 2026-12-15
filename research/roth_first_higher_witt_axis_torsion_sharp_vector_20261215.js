let checks=0;function f(t,p){return ((t%p)+p)%p}function inv(t,p){for(let z=1;z<p;z++)if(f(t*z,p)===1)return z;throw Error("nonunit")}
for(const p of [3,5,7,11,13,17])for(let d=2;d<=Math.min(7,p-1);d++)for(let start=1;start+d<=p;start++){
 const roots=Array.from({length:d},(_,i)=>start+i);
 const den=roots.map((r,i)=>roots.reduce((x,y,j)=>j===i?x:f(x*(r-y),p),1));
 for(let v=1;v<p;v++)for(let u=0;u<p;u++){
 const L=roots.map((r,i)=>f(den[i]*(u-r*v),p));
 const Q=L.map((_,i)=>L.reduce((a,b,j)=>j===i?a:f(a*b,p),1));
 const top=f(Q.reduce((a,b,i)=>a+b*inv(den[i],p),0),p);
 if(roots.some(r=>f(r*v,p)===u)&&top===0)throw Error("sharp vector");
 checks++;
 }}
console.log({checks});
