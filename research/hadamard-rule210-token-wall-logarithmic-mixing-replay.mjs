
function step(w,t,z){let zz=(w<<2)|z;return (w^(~zz&(zz>>1)))&((1<<t)-1)}
// Role: 0 singleton zero, 1 active one, 2 follower. Bits j are numbered 1..t.
function roles(w,t){let out=[],follow=0;for(let j=0;j<t;j++){let b=w>>j&1;if(follow){out.push(2);follow=0}else if(b){out.push(1);follow=1}else out.push(0)}return out}
let checks=0,change=0;
for(let t=1;t<=14;t++)for(let w=0;w<2**t;w++){
 let old=roles(w,t),C=step(w,t,3),rc=roles(C,t),A=step(w,t,0),ra=roles(A,t),B=step(w,t,2),rb=roles(B,t);
 if(old.some((r,j)=>ra[j]!==r||rc[j]!==r)||B!==(C^1))throw Error('preservation');
 let differ=true;for(let j=1;j<t;j++){if((rc[j]===2)!==(rb[j]===2)!==differ)throw Error('parser mismatch');if(differ)change++;differ=differ&&((C>>j&1)===1);checks++}
}
function test(trials,t,k){let seed=0x326784a,count=0,retained=0;function rng(){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0}
let J=Math.max(3,Math.floor(Math.log2(k)+2)),mask=(1<<t)-1;
for(let tr=0;tr<trials;tr++){let a=rng()&mask,b=a,rs=roles(a,t),j=rs.findIndex((r,i)=>i>=J-1&&i<=t-2&&r===0);if(j<0)continue;let ok=true;for(let i=0;i<k-1;i++){let za=rng()&3,zb=rng()&3,Ca=step(a,t,3),Cb=step(b,t,3),bits=((1<<(j-1))-1)<<1,hit=(za===2&&(Ca&bits)===bits)||(zb===2&&(Cb&bits)===bits);if(hit)ok=false;a=step(a,t,za);b=step(b,t,zb);
if(ok&&(((a^b)>>j)!==0||roles(a,t)[j]!==0||roles(b,t)[j]!==0))throw Error('wall leaked');if(ok)count++}
if(ok)retained++}return {trials,t,k,J,count,retained}}
console.log({checks,change,test:test(1000,28,2000)});
