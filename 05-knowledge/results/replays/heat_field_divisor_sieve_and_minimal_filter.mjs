import assert from 'node:assert/strict';
const primes=(n)=>Array.from({length:n-1},(_,i)=>i+2).filter(x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;});
const units=(p)=>Array.from({length:(p-1)/2},(_,i)=>i+1);
const power=(a,e,p)=>{let t=1;while(e){if(e%2)t=t*a%p;a=a*a%p;e=Math.floor(e/2);}return t;};
const sign=(x,p)=>Math.min(x%p,p-x%p);
const odd=(a,p)=>a%2?a:p-a;
function win(p,degree){
 const U=units(p), H=[...new Set(U.map(x=>sign(power(x,degree,p),p)))];
 if(H.length*degree!==U.length)throw Error("group");
 const seen=new Set();let best=2*p, vec=[];
 for(const x of U){if(seen.has(x))continue;const C=H.map(h=>sign(x*h,p));for(const u of C)seen.add(u);
 const G=C.map(y=>odd(y,p));
 for(let w=1;w<best;w++)if(G.every(g=>w%g===0||w===2*p-g)){best=w;vec=G;break;}
 }
 return {p,degree,H:H.length,best,cost:p*H.length*best,vec};
}
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);const lcm=(a,b)=>a/gcd(a,b)*b;
function grow(p,d){
 const H=[...new Set(units(p).map(x=>sign(power(x,d,p),p)))]; const seen=new Set();let best;
 for(const x of units(p)){if(seen.has(x))continue;const C=H.map(h=>sign(x*h,p));C.forEach(y=>seen.add(y));
 const a=C.map(y=>odd(y,p)).sort((a,b)=>a-b);
 const G=a.filter(v=>v>1).reduce((g,v)=>lcm(lcm(g,BigInt(v)),BigInt(2*p-v)),1n);
 if(!best||G<best.g)best={p,d,a,g:G};
 }
 return {...best,g:best.g.toString()};
}
const cut=d=>{let p=2*d+2;while((p-1-2*d)**3<=(4*d)**3*(2*p-1))p++;return p;};
const expected={2:[[5,1],[13,9]],3:[[7,1],[13,5]],4:[[17,13]],5:[[11,1],[31,25],[41,27]],7:[[29,17],[43,49]],8:[[17,1]],9:[[19,1],[37,31]]};
for(const d of [2,3,4,5,7,8,9]){
 const tested=primes(cut(d)).filter(p=>(p-1)%(2*d)===0).map(p=>win(p,d));
 assert.deepEqual(tested.filter(a=>a.best<2*a.p).map(a=>[a.p,a.best]),expected[d]);
}
let checks=0;
for(let k=3;k<=199;k+=2)for(let a=1;a<k;a+=2){
 if(gcd(BigInt(k),BigInt(a))!==1n)continue;
 const live=Array(2*k+1).fill(false);live[0]=true;
 for(let w=1;w<=2*k;w++){
  live[w]=[a,2*k-a].some(g=>w>=g&&live[w-g]);
  assert.equal(live[w],w%a===0||w===2*k-a||w===2*k);checks++;
 }
}
const examples=[[17,2,"389025"],[19,3,"19635"],[29,2,"32671363725"],[37,3,"144761259825"]];
for(const [p,d,g] of examples)assert.equal(grow(p,d).g,g);
console.log({checks,cutoffs:Object.fromEntries(Object.keys(expected).map(d=>[d,cut(+d)])),examples});
