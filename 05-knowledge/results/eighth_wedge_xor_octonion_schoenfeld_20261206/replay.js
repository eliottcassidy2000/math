'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
const X=[0,1,2,3,4,5,6,7], exp=[1,2,4,3,6,7,5];
const frob=x=>x===0?0:exp[2*exp.indexOf(x)%7];
const g=(a,b)=>!a||!b?[a^b,1]:a===b?[0,-1]:
 [a^b,[1,2,4].includes((exp.indexOf(b)-exp.indexOf(a)+7)%7)?1:-1];
for(const a of X)for(const b of X){
 const [c,s]=g(a,b),[d,t]=g(frob(a),frob(b));
 ok(frob(c)===d&&s===t,'octonion automorphism');
 if(!a||!b)continue;
 for(const x of X){
  const [y,e]=g(b,x),[z,f]=g(a,y),[u,h]=g(a,x),[v,i]=g(b,u);
  ok(z===v&&e*f+h*i===(a===b?-2:0),'Clifford');
 }
}
const count=[0,0,0,0],set=new Set();
for(let i=4;i<8;i++)for(let j=i;j<8;j++){
 const k=Math.min(i^j,(i^j)^7); count[k]+=i===j?1:2;set.add(i^j);
}
ok(count.join()==='4,4,4,4'&&set.size===4,'weighted wedge');
for(let n=3;n<102;n+=2){
 const mod=x=>(x%n+n)%n, rr=(n-1)>>1;
 const G=x=>Math.abs(x), D=(a,b)=>[[a,b],[a,-b],[-a,b],[-a,-b],[b,a],[b,-a],[-b,a],[-b,-a]];
 function gcd(a,b){return b?gcd(b,a%b):a;}
 function phi(a){let r=0;for(let k=1;k<=a;k++)if(gcd(a,k)===1)r++;return r;}
 for(let t=1;t<=rr;t++){
  let F=0,R=0;const O=new Set();
  for(let a=-rr;a<=rr;a++)for(let b=-rr;b<=rr;b++){
   const z=mod(a*b);
   if(z===t)F++;
   if(z!==t&&z!==n-t)continue;
   if(a===b)R++;
   O.add(D(a,b).map(p=>p.join(',')).sort()[0]);
  }
  let sum=0;for(let d=1;d<=n;d++)if(n%d===0&&t%d===0)sum+=d*phi(n/d);
  ok(sum===F&&4*O.size===F+R,'odd table wedge/deck');
 }
}
console.log('Binary wedge, octonion/Clifford signs, and modular D4 orbit formulas checked.');
