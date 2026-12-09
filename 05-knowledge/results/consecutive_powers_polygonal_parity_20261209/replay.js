// node replay.js

const ok=(c,s)=>{if(!c)throw Error(s)};
function fibres(r){
 const delta=r*r*(r*r-1)/12,ans=[];
 for(let f=1; f*f<=delta;f++) if(delta%f===0){
  const g=delta/f;if((g+f)%2)continue;
  const P=(f+g)/2,V=(g-f)/2,D=r*r+4*P,rt=Math.floor(Math.sqrt(D)); if(rt*rt!==D||(rt-r)%2)continue;
  const q=(rt-r)/2;if(q<=0)continue;const p=q+r,num=2*(P+V)-r*(p+q-1);
  if(num>0)ans.push({r,p,q,P,V,num,stepOne:num%(2*r)===0,oddRail:num%r===0&&(num/r)%2===1});
 }
 return ans;
}
let x=[],y=[];for(let r=2;r<=512;r++){const s=fibres(r);x.push(...s);y.push(...s.filter(z=>z.oddRail));}
ok(x[0].r===9&&x[0].p===17&&x[0].q===8&&x[0].num/(2*x[0].r)===18,'first unequal');
ok(y[0].r===288&&y[0].num/y[0].r===5451&&y[0].p===863&&y[0].q===575,'first odd rail');
function qsum(t,d,p){t=BigInt(t);d=BigInt(d);let s=0n;for(let i=0;i<p;i++){s+=t*t;t+=d;}return s;}
for(const {r,p,q,num,stepOne} of x){const left=qsum(num,2*r,p),right=qsum(num+2*r*p,2*r,q);ok(left===right,'rational fiber exact');}
for(const p of [2,3,4,5,6,7,8,9,10,11,12,13,14]){
 let bin=(a,b)=>b<0||b>a?0:b===0?1:a*bin(a-1,b-1)/b;
 let u=0;for(let k=3;k<=p;k+=2)u+=bin(p,k)*(2*p)**(3-k)/(2*p*p);
 ok(u<1,'3–14 power bound');
}
const A=(d,k,r)=>{let z=0;for(let j=0;j<k;j++)z+=j+1+(d*(k-1-j)+r)*j*(j+1)/2;return z;};
const bin=(n,k)=> k===0?1:n<k?0:n*bin(n-1,k-1)/k;
for(let d=1;d<=9;d++)for(let k=1;k<=20;k++)for(let r=0;r<d;r++){
 ok(A(d,k,r)===bin(k+1,2)+r*bin(k+1,3)+d*bin(k+1,4),'grading');
}
let r=1n,h=2n;for(let j=0;j<7;j++){ok(12n*h*h-47n*r*r===1n&&r%2n===1n,'Pell recurrence');[r,h]=[48n*h+95n*r,95n*h+188n*r];}
const Y=y[0],u=Y.num/Y.r;
console.log({firstUnequal:x[0],firstOdd:Y,oddRanges:[[u,u+2*(Y.p-1)],[u+2*Y.p,u+2*(Y.p+Y.q-1)]],oddCommon:qsum(u,2,Y.p).toString(),unitFirstCommon:qsum(18,1,17).toString()});

const K=16665n,R=64n,D=36n*K*K-3n*R**4n;
const x0=797904n,u0=8n;
ok(x0*x0-D*u0*u0===3n*R*R&&99737n**2n<D&&D<99738n**2n,'odd Pell seed and nonsquare');
const h0=x0/6n;
ok((K*u0+h0)%R===0n,'odd Pell midpoint');
ok(qsum(6195,2,1320)===qsum(6195+2*1320,2,808),'literal odd Pell seed');
