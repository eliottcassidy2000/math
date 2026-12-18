# No 67-gap depth-six affine run through 4×10^18

The [72-gap exclusion](https://github.com/eliottcassidy2000/math/blob/29ceb9d1bf52ddc52b48a8de0d34fe532f6f4f47/research/littlewood-gilbreath-affine-cap1476-no-72-gaps-through-4e18.md) extends to length 67. Consequently **there are at most 66 consecutive gaps** in the marked affine depth-six family with all prime sites below 4×10^18. This uses the [published exhaustive prime-gap data](https://sweet.ua.pt/tos/gaps.html) for the physical gap cap 1476. There is no attainment claim and no claim about arbitrary Gilbreath rows.

The family is gap(j)=u+(v−u)b_(j mod 8)+a floor(j/8), with even u<v, nonzero even a, and both parity quartets of the length-eight mask having XOR one. By the [mod 3 and 5 calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/81cfcc548fd33ff07e62fdf9d8a204ba8930938e/abstract-concepts/gilbreath-depth-six-affine-drift-gap100-wheel.md), a run of 67 gaps starting above 257 requires 30|a. The first eight complete blocks give 7|a|≤1474. With the multiple-of-30 restriction this still allows |a|=210; **both signs of 210 are included in the replay below**. A final partial block changes the height cap separately on the two mask values; the census retains that condition exactly.

## Local shapes and concrete starts

For each mask and drift, compute the separate allowed u and v intervals. Filter the residue pair (u,v) modulo 210 using the first 8p sites for p=3,5,7, then test every prime up to the number of sites against the actual cumulative offsets. This leaves **39** shapes at 67 gaps. The shapes passing this test are only candidates: the next stage builds their actual initial-prime residues by CRT through 47 and tests each integer lift in the specified range. All are excluded by 197. The last shape to die is a=30, u=12, v=918, mask 232, low bit first. Its 4,447,872 seeds through 47 reduce to one surviving start through 193 and none through 197.

Starts at most 257 need no modular lift. The maximum span of 67 consecutive prime gaps starting there is 418, checked by elementary sieve to 1000. Any 67-gap affine tape here has eight full blocks, so even the weakest positive even nonconstant drift forces a span across those blocks of at least 8(2+4+⋯+16)=576. This argument uses consecutivity only for those small starts and positivity of the individual affine gap values. For larger starts the sieve excludes even the prescribed prime sites.

## Exact replay (JavaScript)

```js
function shapes(N){
const W=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79].filter(p=>p<=N+1), A=[];
function offsets(a,u,v,b,L){let S=[0];for(let j=0;j<L;j++)S.push(S[j]+((b>>(j&7))&1?v:u)+a*(j>>3));return S;}
function survives(S,p,L){let lo=0,hi=0,n=0;for(let i=0;i<L;i++){const t=(S[i]%p+p)%p;if(t<32){const bit=1<<t;if(!(lo&bit)){lo|=bit;if(++n===p)return false;}}else if(t<64){const bit=1<<(t-32);if(!(hi&bit)){hi|=bit;if(++n===p)return false;}}else {return new Set(S.slice(0,L).map(v=>(v%p+p)%p)).size<p;}}return true;}
for(let a=-210;a<=210;a+=30)if(a)for(let b=0;b<256;b++){
const f=i=>(b>>(i&7))&1;if([0,1].some(i=>(f(i)^f(i+2)^f(i+4)^f(i+6))!==1))continue;
const J=[0,0];for(let i=0;i<N;i++)J[f(i)]=i>>3;
const low=J.map(j=>2-Math.min(0,a*j)), high=J.map(j=>1476-Math.max(0,a*j));if(low.some((x,i)=>x>high[i]))continue;
const R=[3,5,7].map(p=>{let T=new Uint8Array(p*p);for(let u=0;u<p;u++)for(let v=0;v<p;v++)T[u*p+v]=survives(offsets(a,u,v,b,8*p-1),p,8*p);return T;});
for(let ru=0;ru<210;ru+=2)for(let rv=0;rv<210;rv+=2){
if([3,5,7].some((p,i)=>!R[i][(ru%p)*p+rv%p]))continue;
for(let u=low[0]+(ru-low[0]%210+210)%210;u<=high[0];u+=210)for(let v=low[1]+(rv-low[1]%210+210)%210;v<=high[1];v+=210)if(v>u){
const S=offsets(a,u,v,b,N);if(W.every(p=>survives(S,p,S.length)))A.push([a,u,v,b,S]);
}
}
}return A;}
function lift(S){
const X=4000000000000000000n-BigInt(S.at(-1)),ps=[];
for(let p=2;p<=257;p++)if(!ps.some(d=>p%d===0))ps.push(p);
const good=ps.map(p=>{let ok=new Uint8Array(p).fill(1);for(const v of S)ok[(p-v%p)%p]=0;return ok;});
let R=[0],M=1;
function piv(M,p){const r=Number(BigInt(M)%BigInt(p));return Array.from({length:p},(_,i)=>i).map(i=>i*r%p).reduce((a,v,i)=>(a[v]=i,a),[]);}
let n0=0;for(;ps[n0]<=41;n0++){const p=ps[n0],I=piv(M,p),T=[];for(const r of R)for(let z=0;z<p;z++)if(good[n0][z])T.push(r+M*I[(z-r%p+p)%p]);R=T;M*=p;}
let pools=R.map(BigInt),m=BigInt(M);
for(;ps[n0]<=47;n0++){const p=ps[n0],PB=BigInt(p),I=piv(m,p),j=good[n0];const T=[];for(const r of pools){const rr=Number(r%PB);for(let z=0;z<p;z++)if(j[z]){const s=r+m*BigInt(I[(z-rr+p)%p]);if(s<=X)T.push(s);}}pools=T;m*=PB;}
const count=new Array(ps.length-n0).fill(0), bigger=ps.slice(n0).map(BigInt), survivors=[];
for(const r of pools)for(let A=r;A<=X;A+=m){if(A<=257n)continue;let i=0;for(;i<bigger.length;i++){if(!good[n0+i][Number(A%bigger[i])])break;count[i]++;}if(i===bigger.length)survivors.push(String(A));}
const i=count.indexOf(0);return {seed:pools.length,first:i<0?null:ps[n0+i],prev:i>=1?count[i-1]:null,survivors};}
const out=shapes(67).map(([a,u,v,b,S])=>({a,u,v,b,...lift(S)}));
if(out.length!==39 || out.reduce((x,z)=>x+z.seed,0)!==21308008 ||
   out.some(z=>z.survivors.length) || Math.max(...out.map(z=>z.first))!==197)
 throw Error(JSON.stringify(out));
const last=out.find(z=>z.first===197);
if(JSON.stringify(last)!==JSON.stringify({a:30,u:12,v:918,b:232,seed:4447872,first:197,prev:1,survivors:[]}))
 throw Error(JSON.stringify(last));
const primes=[];
for(let n=2;n<=1000;n++)if(!primes.some(p=>n%p===0))primes.push(n);
let span=0,seen=0;
for(let i=0;primes[i]<=257;i++){
 if(!primes[i+67])throw Error("small sieve insufficient");
 span=Math.max(span,primes[i+67]-primes[i]);seen++;
}
if(!seen||span!==418)throw Error("small span mismatch");
```

The narrow cutoff is a finite check adapted to this particular affine family, not an unconditional global bound on Gilbreath's leading entry.
