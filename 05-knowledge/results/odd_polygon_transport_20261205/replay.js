"use strict";
const assert=(b,m)=>{if(!b)throw Error(m)};
function paths(out){const n=out.length,N=1<<n,d=new Float64Array(N*n);for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(s>>i&1){let w=out[i]&~s;while(w){let b=w&-w,j=31-Math.clz32(b);d[(s|b)*n+j]+=d[s*n+i];w^=b}}return d.slice((N-1)*n).reduce((a,b)=>a+b,0)}
function circ(n){return Array.from({length:1<<((n-1)/2)},(_,m)=> paths(Array.from({length:n},(_,i)=>Array.from({length:(n-1)/2},(_,j)=>j+1).reduce((o,s)=>o|(1<<((i+(m>>(s-1)&1?s:n-s))%n)),0))))}
function word(a){let p=1n,q=1n,b=0n;for(const k of a){b=3n*b+q;p*=3n;q<<=BigInt(k)}return [p,q,b]}
function signedShort(e,L){const ans=new Map();for(let k=1;k<=L;k++){const p=3n**BigInt(k);let cap=k;if(e===-1n){while(2n**BigInt(cap+1)<p)cap++}else cap=2*k;const test=(a,S,q,b)=>{if(a.length<k){let lim=S-k+a.length+1;for(let j=a.length===k-1?lim:1;j<=lim;j++)test([...a,j],S-j,q<<BigInt(j),3n*b+q);return}const D=q-p;if(e*b%D)return;const y=e*b/D;if(y<=0n||y%2n===0n)return;let x=y,vs=[];for(const j of a){vs.push(x);const t=3n*x+e,q=1n<<BigInt(j);if(t%q||t/q%2n===0n)return;x=t/q}if(x!==y||new Set(vs).size!==k)return;const min=vs.reduce((a,b)=>a<b?a:b);if(y===min)ans.set(min.toString(),[k,vs.map(String),a.map(Number)]);};for(let s=k;s<=cap;s++)test([],s,1n,0n);}
return [...ans];}
function oddCycleMasks(out){const n=out.length,cs=[];const dfs=(a,v,s,k)=>{if(k>=3&&k%2&&out[v]>>a&1)cs.push([s,k]);for(let u=a+1;u<n;u++)if(!(s>>u&1)&&out[v]>>u&1)dfs(a,u,s|1<<u,k+1);};for(let a=0;a<n;a++)dfs(a,a,1<<a,1);return cs}
const board63=[32,221,217,1,169,142,185,9],cs=oddCycleMasks(board63);let ds=0;for(let i=0;i<cs.length;i++)for(let j=0;j<i;j++)if(!(cs[i][0]&cs[j][0]))ds++;
const c=circ(7);assert(c.join()==="175,175,175,189,189,175,175,175","circ7");
const neg=signedShort(-1n,14),pos=signedShort(1n,9);assert(neg.map(x=>x[0]).join()==="1,5,17"&&pos.map(x=>x[0]).join()==="1","short cycle");
const ex=word([1,1,2]);assert(ex.join()==="27,16,19","counterfeit");
assert(paths(board63)===63&&1+2*cs.length+4*ds===63,"63 OCF");
const summary={circ7:c,neg,pos,example:ex.map(String),board63,cyclesByLength:Object.fromEntries([3,5,7].map(k=>[k,cs.filter(s=>s[1]===k).length])),disjointPairs:ds,orderF5:[641,6700417].map(x=>{let p=x-1,k=0;while(p%2===0){p/=2;k++}return {x,k,p}})};
const mp=(a,e,m)=>{let r=1n;while(e){if(e&1n)r=r*a%m;a=a*a%m;e>>=1n}return r};
const prime=(p)=>{if(p<2)return false;for(let i=2;i*i<=p;i++)if(p%i===0)return false;return true};
assert([641,6700417,17449].every(prime),"prime trial division");
const F=4294967297n;
assert(641n*6700417n===F&&6700416n===128n*3n*17449n,"F5 factors");
assert(mp(2n,4362n,17449n)===17448n,"even order");
const cyc=["2787373473","1447290073","1159172142","4073853537"].map(BigInt);
assert(cyc.every((x,i)=>x*x%F===cyc[(i+1)%4]),"F5 square polygon");
summary.F5SquareCycle=cyc.map(String);
console.log(JSON.stringify(summary,null,2));
