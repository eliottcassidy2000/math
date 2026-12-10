"use strict";
function obs(q,r){
 if(r===1)return [q-(Math.ceil(q/2)-1),q-Math.ceil(q/2)];
 let a=0,b=1,c=1,d=1;
 while(r*b-q*a>b||q*c-r*d>d){
  const y=q*(a+c)-r*(b+d);if(!y)throw Error("unexpected exact stop");
  if(y<0){a+=c;b+=d;}else{c+=a;d+=b;}
 }
 const S=q*c-r*d,T=r*b-q*a;
 return [S+T,S*T];
}
const zeta=Math.PI**2/6;
function li(x){let s=0,v=x;for(let j=1;j<=180;j++,v*=x)s+=v/(j*j);return s;}
const predicted=2*(li(2/3)-li(1/3))/zeta;
const results=[];
for(const q of [11,101,1009,10007,100003]){
 const A=new Map();for(let r=1;r<q/2;r++){
  const k=obs(q,r).join(",");
  A.set(k,(A.get(k)||0)+1);
 }
 let doubles=0;for(const c of A.values()){if(c>2)throw Error("more than two");if(c===2)doubles++;}
 results.push({q,doubles,fraction:4*doubles/(q-1)});
}
console.log(JSON.stringify({predicted,results}));
