# The Gloden library's width–radix-density frontier before 326 slots

The [284-slot example](https://github.com/eliottcassidy2000/math/blob/4b0aafec3d7eb0cbf4a99002799da606e0a5e31c/research/prouhet-284-slot-sextic-library-exact-radix-exception.md) tolerates two bad radix classes mod 59. With 30 extra slots, two classes **mod 509** suffice instead, reducing the density by 509/59. No extra marks are needed.

Fix Gloden's 14-mark switch, and demand a 128-mark companion of the form ∏(1−z^s) over any seven positive steps with distinct subset sums. Among layouts of width at most 325, the exact Pareto points with bad-radix density below 1 are:

| Slots | Six prime steps | Bad classes | Density |
|---:|:---|:---|:---|
| 284 | 23,29,31,43,47,109 | 22,51 mod 59 | 2/59 |
| 304 | 23,31,37,41,43,127 | 88,127 mod 149 or 137,483 mod 509 | 2/149 + 2/509 − 4/(149·509) |
| 314 | 23,31,41,43,47,127 | 137,483 mod 509 | 2/509 |

Only the indicated single prime factors appear at each failing condition. A base failing both tests in the middle row has divided gcd 149·509. These are overlapping widths, not disjoint widths; they are exact only in the specified stencil class. The distinction is between the number of residue classes and their density, not actual prime weighting.

## Why this is exhaustive

For step primes 2,3,5,7,11,13,17,19, the cyclotomic norm is zero, so Φ_s divides the divided Gloden switch over the integers. For every prime p≡1 mod s, s−1 residue classes then fail at p. By CRT and the divergence of the reciprocal prime sum in this progression, the good radices have natural density zero. Thus these step primes cannot contribute to a point with density below one.

Every multiple of a rejected prime is rejected too, so the least possible composite step is 23²>325. Repeated steps violate the distinct-subset-sum requirement. The only remaining choices are seven different primes, or step 1 and six different primes. With those small primes discarded, the other five prime steps cost at least 23+29+31+37+41. The width cap excludes primes greater than 162. The only potential linear obstructions are norm factors p≡1 mod s (the table has no factor p=s). Almost every linear obstruction has norm valuation two: reciprocal symmetry gives the distinct inverse pair, and valuation two prevents a third root or any simultaneous lift mod p². The sole exception is (s,p)=(157,5653), with valuation four and four roots, checked below. Different step primes in this finite table have distinct linear-obstruction primes. CRT consequently gives the good density as the product of (p−r)/p, where r is the common root count. The span is 1 plus the step sum, and distinct subset sums give exactly the required 128 marks.

## Replay
```js
const P = Array(103).fill(0n);
for (const x of [0,18,27,58,64,89,101]) P[x]++;
for (const x of [1,13,38,44,75,84,102]) P[x]--;
const Q=P.slice();
for(let d=0;d<7;d++){for(let i=1;i<Q.length;i++)Q[i]+=Q[i-1];if(Q.pop())throw Error("moment");}
function norm(q,p){let c=Array(p).fill(0n);q.forEach((x,i)=>c[i%p]+=x);let M=Array.from({length:p-1},(_,i)=>Array.from({length:p-1},(_,j)=>c[(i-j+p)%p]-c[(p-1-j+p)%p]));
let h=1n;for(let k=0;k<p-2;k++){if(!M[k][k]){let i=M.findIndex((a,i)=>i>k&&a[k]);if(i<0)return 0n;[M[i],M[k]]=[M[k],M[i]]}let v=M[k][k];for(let i=k+1;i<p-1;i++)for(let j=k+1;j<p-1;j++)M[i][j]=(v*M[i][j]-M[i][k]*M[k][j])/h;h=v}return M.at(-1).at(-1)}
const tab={"23":[],"29":[59],"31":[61],"37":[73,149],"41":[409],"43":[],"47":[563],"53":[23],"59":[353],"61":[4271],"67":[5227],"71":[569,1277],"73":[8761],"79":[132403],"83":[167,50131],"89":[18063439],"97":[61640591],"101":[765379],"103":[7454933],"107":[166295119],"109":[185509061],"113":[9491,48817],"127":[509,278891],"131":[97275883],"137":[145503041],"139":[22467568297],"149":[42017,296213],"151":[1511,3623],"157":[313,5653]};
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true;};
const abs=x=>x<0n?-x:x, assert=x=>{if(!x)throw Error("certificate");};
for(const s of [2,3,5,7,11,13,17,19])assert(norm(Q,s)===0n);
for(let s=23;s<=162;s++)if(prime(s)){
 const L=tab[s];assert(new Set(L).size===L.length&&L.every(p=>prime(p)&&p!==s));
 assert(abs(norm(Q,s))===L.reduce((t,p)=>t*BigInt(p)**BigInt(p===23&&s===53||p===5653&&s===157?4:2),1n));
}
const checks=[[29,59,[22,51]],[37,149,[88,127]],[127,509,[137,483]],[157,5653,[2480,4201,4556,5081]]];
function pow(a,d,p){let v=1n;for(;d;d>>=1n){if(d&1n)v=v*a%p;a=a*a%p;}return v;}
for(const [s,p,expected] of checks){
 const u=BigInt(p),V=[];
 for(let b=2n;b<u;b++)if(pow(b,BigInt(s),u)===1n && Q.reduceRight((a,c)=>(a*b+c)%u,0n)===0n)V.push(Number(b));
 assert(String(V)===String(expected));
}
const L=[1,...Object.keys(tab).map(Number)],best=new Map();
function search(i,steps,sum,used,good,den){
 if(steps.length===7){const w=sum+1,z=best.get(w);if(!z||good*z[1]>z[0]*den)best.set(w,[good,den,steps]);return;}
 for(let j=i;j<L.length;j++){
   const s=L[j];if(sum+s*(7-steps.length)>=325)break;
   const E=used.map(x=>x+s);if(E.some(x=>used.includes(x)))continue;
   let a=good,b=den;for(const p of (tab[s]??[]))if(p%s===1){a*=BigInt(p-(s===157&&p===5653?4:2));b*=BigInt(p);}
   search(j+1,[...steps,s],sum+s,[...used,...E],a,b);
 }
}
search(0,[],0,[0],1n,1n);
let a=0n,b=1n,F=[];
for(const [w,[c,d,S]] of [...best].sort((x,y)=>x[0]-y[0]))if(c*b>a*d){F.push(w);[a,b]=[c,d];}
assert(String(F)==="284,304,314");
```
