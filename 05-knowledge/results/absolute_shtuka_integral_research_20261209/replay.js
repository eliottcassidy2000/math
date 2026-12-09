"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const mod=(x,p)=>(x%p+p)%p;
const a=(p)=>{let n=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(mod(y*y+y-x*x*x+x*x+10*x+20,p)===0)n++;return [p,n,p+1-n]};
const good=[2,3,5,7,13].map(a);
assert(good[0][1]===5&&good[1][1]===5,'11a finite-field counts');
const sq=new Set(Array.from({length:13},(_,i)=>i*i%13));
assert(sq.has(mod(-4,13))&&!sq.has(mod(-11,13)),'13-adic discriminant sectors');
const gcd=(a,b)=>b?gcd(b,a%b):a;
let local=0;
for(let a=1;a<=70;a++)for(let b=1;b<=70;b++)if(gcd(a,b)===1)
for(const p of [3,5,7,11,13,17,19,23])if((a*b*(a+b))%p===0){
 assert(mod(16*(a*a+a*b+b*b),p)!==0,'unit Frey c4');local++;
}
console.log(JSON.stringify({good,freyBadCharts:local}));