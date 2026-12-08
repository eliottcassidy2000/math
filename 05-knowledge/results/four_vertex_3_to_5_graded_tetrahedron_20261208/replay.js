'use strict';
const ck=(x,m)=>{if(!x)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m);
const range=n=>Array.from({length:n},(_,i)=>i), P=S=>S.length?S.flatMap(x=>P(S.filter(y=>x!==y)).map(w=>[x,...w])):[[]];
const usual=(a,b)=>a<b, seam=n=>(a,b)=>a===n-1&&b===0||a<b&&!(a===0&&b===n-1);
const H=(S,E)=>P(S).filter(w=>w.slice(1).every((x,i)=>E(w[i],x)));
for(let n=3;n<=8;n++){
 const L=H(range(n),seam(n));eq(L.length,1+2**(n-2),'seam count');
 const ref=range(n).join();
 const bit=w=>w.slice(0,w.indexOf(n-1)).filter(x=>x!==0).join();
 eq(new Set(L.filter(w=>w.join()!==ref).map(bit)).size,2**(n-2),'subset map');
}
const L=H(range(4),seam(4)),d=new Map();
for(const w of L){const z=w.filter(x=>x!==2).join('');let f=d.get(z)||[];f.push(w.join(''));d.set(z,f);}
eq([...d], [['013',['0123']],['130',['1230','1302']],['301',['2301','3012']]],'actual deletion');
eq(L.filter(w=>w.join()===w.slice().reverse().map(x=>3-x).join()).length,3,'ordinary converse fixed count');
for(const [x,y,a] of [[0,0,'0123'],[1,0,'0222'],[0,1,'1113'],[1,1,'1122']]){
 const e=(u,v)=>((x&&Math.min(u,v)===0&&Math.max(u,v)===2)||(y&&Math.min(u,v)===1&&Math.max(u,v)===3))?!usual(u,v):usual(u,v);
 eq(range(4).map(i=>range(4).filter(j=>i!==j&&e(i,j)).length).sort().join(''),a,'score');
 eq(H(range(4),e).length,1+2*x+2*y,'affine board square');
}
const T=n=>n*(n+1)/2;
for(let a=0;a<12;a++)for(let b=0;b<12;b++)eq(T(a+b+1),T(a)+T(b)+(a+1)*(b+1),'triangular gluing');
for(let r=-2;r<=4;r++)for(let s=-2;s<=4;s++)for(let u=-2;u<=4;u++)for(let v=-2;v<=4;v++){
 const x=r*r+s*s,y=u*u+v*v, b=2*(r*u+s*v),d=2*(s*u-r*v);
 eq((x+y)**2,(x-y)**2+b*b+d*d,'fourth coordinate');
}
console.log('Physical deletion, converse obstruction, board square and Hermitian completion pass.');