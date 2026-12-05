"use strict";
const assert=(p,m)=>{if(!p)throw Error(m)};
const gcd=(a,b)=>{while(b){[a,b]=[b,a%b]}return a<0n?-a:a};
function step(x,e){let y=3n*x+e,j=0;while(y%2n===0n){y/=2n;j++}return [y,j]}
function read(x,e,k){const a=[],v=[x];for(let i=0;i<k;i++){const [y,j]=step(x,e);a.push(j);v.push(y);x=y}return [v,a]}
function eg(a,b){if(!b)return [a,1n,0n];const [g,s,t]=eg(b,a%b);return [g,t,s-a/b*t]}
function mod(a,m){return (a%m+m)%m}
function shadow(N,D,Q,A,M,L){const Z=Q**BigInt(L)*2n*M;const [g,s]=eg(D,Z);assert(g===1n,"invertible shadow");return mod(N*s,Z)}
const rows=[];for(const k0 of [1,2,3,4,8,16,32,64]){const k=BigInt(k0),u=3n**k%4n,xm=1n+u*2n**k,xp=1n+u*4n**k,Y=(1n+u*3n**k)/2n;
const [vm,am]=read(xm,-1n,k0),[vp,ap]=read(xp,1n,k0);
assert(vm.at(-1)===Y&&vp.at(-1)===Y,"matching target");
assert(am.every((a,i)=>a===1+Number(i===k0-1))&&ap.every((a,i)=>a===2+Number(i===k0-1)),"exact exponents");
rows.push({k:k0,u:String(u),minus:String(xm),plus:String(xp),target:String(Y)})}
function checkRational(k0,e){const k=BigInt(k0),r=e===1n?4n:2n,P=3n**k,Q=2n*r**k,D=e*(Q-P),N=D-e*r**k;assert(D>1n&&gcd(D,N)===1n,"reduced noninteger");let n=N;const v=[],a=[];for(let i=0;i<k0;i++){v.push(String(n));const [y,j]=step(n,e*D);a.push(j);n=y}assert(n===N&&new Set(v).size===k0,"primitive rational return");assert(a.every((j,i)=>j===(e===1n?2:1)+Number(i===k0-1)),"rational branch legality");return {N,D,P,Q,v,a};}
const plus=checkRational(3,1n),minus=checkRational(3,-1n);
assert(plus.D===101n&&minus.D===11n,"all-Fermat examples");
const M=3n*5n*17n*257n*65537n;for(let j=0;j<8;j++)for(const R of [plus,minus])assert(gcd(R.D,2n**(2n**BigInt(j))+1n)===1n,"sample Fermat scope");
const least=[];for(let L=1;L<=4;L++){for(const [R,e] of [[plus,1n],[minus,-1n]]){const x=shadow(R.N,R.D,R.Q,0,M,L),[v,a]=read(x,e,3*L);assert(x>0n&&a.every((j,i)=>j===R.a[i%3]),"integer shadow word");assert(v.every((y,i)=>mod(R.D*y-BigInt(R.v[i%3]),M)===0n),"whole observed shadow");assert(R.D*x-R.N>=2n*R.Q**BigInt(L),"starting height guard");assert(R.D*v.at(-1)-R.N>=2n*R.P**BigInt(L),"terminal height guard");least.push({L,sign:String(e),x:String(x),end:String(v.at(-1))});}}
const arbitrary=[];for(const [k,m] of [[24,315n],[60,105n],[48,153n]]){for(const e of [1n,-1n])assert(gcd(checkRational(k,e).D,m)===1n,"finite-bank examples");arbitrary.push({k,m:String(m)})}
const result={rows,plus:{numerators:plus.v,denominator:String(plus.D)},minus:{numerators:minus.v,denominator:String(minus.D)},least,arbitrary};
console.log(JSON.stringify(result,null,2));
