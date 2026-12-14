// Check the subcubic handoff inequality in integer units of 1/32.
let seed=267, checked=0;
const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
const abs=Math.abs;
const sumAbs=L=>L.map(abs).reduce((a,b)=>a+b,0);
function row(s,x,y,z,X,Y){
 const a=16*(1+s)+8,b=40,c=-16*(3+s);
 const val=a*abs(X[3]+z)+b*abs(Y[3]+z)+c*abs(z)+32*abs(X[1]+Y[1])+32*abs(s*X[3]+Y[3]);
 const unary=(36-a)*abs(x)+(36-b)*abs(y)-sumAbs(X)-sumAbs(Y);
 const err=(x,V)=>sumAbs(V.map((v,j)=>v+(j?V[j-1]:x)));
 const E=err(x,X)+err(y,Y);
 return [val+unary+32*(10+3*s)*E,E];
}
for(let i=0;i<20000;i++){
 let s=1+rnd(25),x=rnd(59)-29,y=rnd(57)-28,z=rnd(61)-30;
 let X=[-x,x,-x,x],Y=[-y,y,-y,y];
 const [base]=row(s,x,y,z,X,Y);
 const orig=(16*(1+s)+8)*abs(x+z)+40*abs(y+z)-16*(3+s)*abs(z)+32*abs(x+y)+32*abs(s*x+y)+(24-16*(1+s))*abs(x)-8*abs(y);
 if(base!==orig)throw Error('coherent penalty changed cost');
 const V=X.map(v=>v+(rnd(31)-15)),W=Y.map(v=>v+(rnd(31)-15));
 const [other,E]=row(s,x,y,z,V,W);
 if((!E&&other!==base)||(E&&other<=base))throw Error('copy penalty failed');
 checked++;
}
console.log({checked});
