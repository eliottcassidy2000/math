# Projecting new guards to old holes closes both 1920-clock third targets

[Euclid's small-prime scan](https://github.com/eliottcassidy2000/math/blob/426ab3ccbbdb4eba0f55dcdd667de678002b9874/research/euclid-obstinate-third-target-period480-capacity.md#partial-arithmetic-bounds-period-960-is-also-excluded) bounds new guards without completely factoring the cyclotomic values. At clock 1920, the unmarked capacity still cannot exclude N−2. Keep the same 24 translated [gap-two pair templates](https://github.com/eliottcassidy2000/math/blob/07b5a15e7e549af0e7a7f28461812225bbbb2fad/research/hardy-brier240-third-obstinate-target-defect.md) and retain the residue-class distribution of the old holes:

| Period | Certified holes at N−2 | Certified holes at N+4 |
|---|---:|---:|
| 1920 | at least **56** | at least **171** |
| 3840 | not settled here | at least **155** |
| 7680 | not settled here | not settled here |

These are lower bounds, not exact deficits. Allow every prime with order dividing the stated period and arbitrary placements for primes unused by the pair. Keep the ordering and existing constraints at N,N+2. This does not rule out another construction for three consecutive odd obstinate numbers.

## Projection bound

For each origin pair and target, F is the set of holes modulo 240 before assigning the two spare old primes. Let H_g be the maximum number of holes in one residue class mod g. An exact-order-d guard at clock T intersects at most H_g old fibers, g=gcd(d,240), with exactly T/lcm(d,240) lifts in any met fiber. Thus its capacity against F is at most H_g*T*g/(240d), not T/d. The two old spares contribute at most (H_40+H_D)T/240, where D=80 or 240, and H_240=1 for nonempty F. Taking a sum ignores overlap and therefore can only overestimate coverage.

For each d count eligible prime divisors up to two million by exact division of Φ_d(2). Its remaining exact-order prime factors, if any, exceed two million; bound their number by the largest power of 2,000,001 at most the remaining integer. This includes every eligible exact-order prime but makes no factorization claim. The resulting four coefficients for H_16,H_48,H_80,H_240 are (11,20,36,72) at T=1920 and (28,52,96,193) at T=3840. At N−2, the weakest 1920 certificate has 52 old holes, total old spare budget 6 at period 240, and maxima (8,4,2,1), giving 8(52−6)−88−80−72−72=56. Unlike a total capacity bound, it registers where any new guard can land.

## Replay
```js
const L=2000000,P=new Uint8Array(L+1).fill(1);P[0]=P[1]=0;
for(let p=2;p*p<=L;p++)if(P[p])for(let j=p*p;j<=L;j+=p)P[j]=0;
const values=new Map([[1,1n]]);
function value(d){if(values.has(d))return values.get(d);let x=(1n<<BigInt(d))-1n;for(let j=1;j<d;j++)if(d%j===0)x/=value(j);values.set(d,x);return x}
const gcd=(a,b)=>b?gcd(b,a%b):a;let Rs={};
for(const T of [1920,3840,7680]) {const M={};for(let d=2;d<=T;d++)if(T%d===0&&240%d){let count=0,x=value(d);for(let p=d+1;p<=L;p+=d)if(P[p]&&x%BigInt(p)===0n){count++;while(x%BigInt(p)===0n)x/=BigInt(p)}for(let q=BigInt(L+1);q<=x;q*=BigInt(L+1))count++;let g=gcd(d,240);M[g]=(M[g]??0)+count*T*g/(d*240);}Rs[T]=M}
if(JSON.stringify(Rs)!=="{\"1920\":{\"16\":11,\"48\":20,\"80\":36,\"240\":72},\"3840\":{\"16\":28,\"48\":52,\"80\":96,\"240\":193},\"7680\":{\"16\":68,\"48\":128,\"80\":240,\"240\":483}}")throw Error("arithmetic table");

const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]];
const B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const bank=[...A.map(g=>g.slice(0,2)),[61681,40],...B];
const ok=(a,s,e)=>a.some(g=>e%g[1]===g[2+s]);
const cells=Array.from({length:480},(_,i)=>[i%240,i>=240?1:0]);
const F=cells.filter(([e,s])=>!ok(A,s,e));
const X=[];
for (const omit of B) {
  const L=B.filter(g=>g!==omit).map(([p,d])=>Array.from({length:d},(_,r)=>[p,d,r,(r+d/2)%d]).filter(g=>F.some(([e,s])=>ok([g],s,e))));
  function go(i,a,f) {
    if(i===L.length){if(!f.length)X.push(a);return}
    for(const g of L[i])go(i+1,[...a,g],f.filter(([e,s])=>!ok([g],s,e)));
  }
  go(0,A,F);
}
const check=x=>{if(!x)throw Error("assertion")};
check(X.length===24);
const mod=(a,p)=>(a%p+p)%p;
const W= {"1920":{"16":11,"48":20,"80":36,"240":72},"3840":{"16":28,"48":52,"80":96,"240":193},"7680":{"16":68,"48":128,"80":240,"240":483}}; 
for(const t of [-2,4]){
const best=[Infinity,Infinity,Infinity], witness=[];
for(const a of X){
  const sub=[1,0].map(s=>a.filter((g,j)=>cells.some(([e,k])=>k===s&&ok([g],s,e)&&!ok(a.filter((_,i)=>i!==j),s,e))));
  for(let j=0;j<2;j++)check(cells.every(([e,s])=>s!==1-j||ok(sub[j],s,e)));
  check(sub[0].length===13&&sub[1].length===7&&sub[0].filter(g=>sub[1].includes(g)).map(g=>g[0]).join()==="3");
  const free=bank.filter(([q])=>!a.some(g=>g[0]===q)).map(g=>g[1]).sort((a,b)=>a-b);
  const D=free[1]; check(free[0]===40&&(D===80||D===240));
  const M=sub.map((rows,j)=>Array.from({length:j?48:240},(_,s)=>{
    const z=new Uint8Array(240);
    for(const g of rows){
      const p=BigInt(g[0]),d=g[1],q=mod((1n<<BigInt((g[3-j]+s)%d))+BigInt(t-2*j),p);
      for(let r=0,v=1n;r<d;r++,v=v*2n%p)if(v===q){for(let e=r;e<240;e+=d)z[e]=1;break}
    }return z;
  }));

for(let x=0;x<240;x+=2)for(let y=0;y<48;y+=2){
 const C=new Uint8Array(40),E=new Uint8Array(D),A16=new Uint8Array(16),A48=new Uint8Array(48),A80=new Uint8Array(80);let raw=0;
 for(let e=0;e<240;e++)if(!(M[0][x][e]||M[1][y][e])){raw++;C[e%40]++;E[e%D]++;A16[e%16]++;A48[e%48]++;A80[e%80]++}
 const old=Math.max(...C)+Math.max(...E), h=[Math.max(...A16),Math.max(...A48),Math.max(...A80),1];
 for(const [i,T] of [1920,3840,7680].entries()){
  const weights=Object.values(W[T]), v=(T/240)*(raw-old)-weights.reduce((sum,w,i)=>sum+w*h[i],0);
  if(v<best[i]){best[i]=v;witness[i]=[x,y,raw,old,...h]}
 }
}
}
const want=t===-2?[56,-81,-547]:[171,155,-67];
check(String(best)===String(want));
console.log({t,best,witness});
}
```
