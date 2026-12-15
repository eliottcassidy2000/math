'use strict';
console.log(JSON.stringify((()=>{
const assert=(x,s)=>{if(!x)throw Error(s)};
const mod=(a,m)=>(a%m+m)%m;
const v=(x)=>x===0?Infinity:Math.log2(Math.abs(x)&-Math.abs(x));
const inv=(a,m)=>{let b=m,x=1,y=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a%b];[x,y]=[y,x-q*y]}return mod(x,m)};

const A=-15745932530829089880n,B=24028219957095969426339278400n;
const ns=[];for(let p=3;p<1600;p+=2)if(!ns.some(q=>q*q<=p&&p%q===0))ns.push(p);
const out=[];let gen;
function evaluate(p,u,a,b,getRoot=false){
 const discr=mod(u*u*a*a-4*a*a*a-4*u*u*u*b-27*b*b+18*u*a*b,p);if(!discr)return;
 const sq=Array.from({length:p},()=>[]);for(let y=0;y<p;y++)sq[y*y%p].push(y);
 const pts=[];for(let x=0;x<p;x++)for(const y of sq[mod(x*x*x+u*x*x+a*x+b,p)])pts.push([x,y]);
 const add=(P,Q)=>{if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,w]=Q;if(x===z&&mod(y+w,p)===0)return null;
  const l=x===z?mod((3*x*x+2*u*x+a)*inv(mod(2*y,p),p),p):mod((w-y)*inv(mod(z-x,p),p),p);
  const r=mod(l*l-u-x-z,p);return [r,mod(l*(x-r)-y,p)]};
 const mul=(n,P)=>{let R=null;while(n){if(n%2)R=add(R,P);P=add(P,P);n=Math.floor(n/2)}return R};
 const N=pts.length+1,S=v(N);let j=0;let root=null;
 for(const P of pts){let Q=mul(N/2**S,P),k=0;while(Q){const old=Q;Q=add(Q,Q);k++;if(!Q&&k>j)root=old[0];assert(k<=S,"group");}j=Math.max(j,k)}
 return [N,S-j,j,root]
}
for(const p of ns.filter(p=>p%8===1)){
 const a=Number((A%BigInt(p)+BigInt(p))%BigInt(p)),b=Number(B%BigInt(p)),u=inv(4,p);
 const z=evaluate(p,u,a,b);if(!z)continue;
 const roots=[mod(-4581539664,p),mod(2346026160,p),mod(mod(8942054015,p)*u,p)];if(p===89)gen=roots.indexOf(z[3]);
 if(z[1]!==3)continue;
 const qs=roots.map(x=>{assert(mod(x*x*x+u*x*x+a*x+b,p)===0,"root");const al=mod(3*x+u,p),be=mod(3*x*x+2*u*x+a,p);return evaluate(p,mod(-2*al,p),mod(al*al-4*be,p),0)[1]===2?1:0}); out.push([p,z[1],z[2],qs]);}
const want={73:"111",521:"100",1049:"001",1409:"000"};for(const [p,e,f,q] of out)if(p in want)assert(e===3&&q.join("")===want[p],"Frobenius witness");assert(Object.keys(want).every(p=>out.some(row=>row[0]===+p))&&gen===1,"missing witness");return {gen,out};
})(),null,2));
