# No sixteen marked primes at spacing 150 through 10^13

The [sharp actual gap-cap 42 result](https://github.com/eliottcassidy2000/math/blob/a5b619f5ca08ee9cac8de1edead7dec7da88bc7b/research/weil-gilbreath-actual-prime-sharp-tied-gap-cap-42.md) realizes its two shapes separately. The [prime-89 guard certificate](https://github.com/eliottcassidy2000/math/blob/be1c096b64aeef86250494978f0f9071c2866e32/research/littlewood-gilbreath-cap42-spacing150-exact-guard-ceiling-89.md) would realize both, at the least wheel-compatible separation 150, assuming Dickson. Here an unconditional exhaustive finite search shows that neither orientation at separation 150 has **even all sixteen marked sites prime** when the first start is at most 10^13. No histogram, suffix, guard or consecutiveness restriction is imposed on this search.

The forward offsets are 0, 2, 42, 54, 68, 80, 120, 144, 150, 152, 194, 200, 222, 228, 270, 294. Reflection replaces each offset h by 294−h and sorts them. Through prime 31 each has 453,600 surviving residue classes modulo 200,560,490,130. This is expected because negation followed by translation bijects the wheel classes, but endpoints of the positive interval and higher primality need not match.

| Orientation | In range after 31 | After 97 | After 997 | All marked pass base-2 strong test |
|---|---:|---:|---:|---:|
| Forward | 22616606 | 377481 | 558 | 0 |
| Reflected | 22616535 | 378908 | 585 | 0 |

For starts at most 31, direct trial division checks the small-prime boundary. For larger starts, a small-prime divisor is always proper. The strong base-2 test is used only as a **compositeness certificate on failures**; no deterministic primality range for a single base is assumed. The replay also checks any surviving tuple by exact trial division, though there were none.

This expands the [finite seven-chunk veto](https://github.com/eliottcassidy2000/math/blob/f9d1b256aec39c217c0d4b61347b52221c4239bc/research/weil-gilbreath-seven-chunk-inventory-prime-veto.md) to *all* starts in a larger interval. The [joint wheel recentering](https://github.com/eliottcassidy2000/math/blob/d44f9528152df3d2bb19befe3ab4772a1c1ca632/research/weil-gilbreath-repunit-wheel-exact-histogram-recentering.md) is an exact integer-law result at these addresses, not an input for the scan. The discrepancy between an admissible CRT progression and actual primes persists at this search range. This does not settle spacing 150 beyond the cutoff, other separations, or any prime-gap asymptotic.

```js
const LIM=10**13,H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],H2=H.map(x=>294-x).reverse();
function prime(p){if(p<2)return false;if(p%2===0)return p===2;for(let i=3;i*i<=p;i+=2)if(p%i===0)return false;return true;}
const ps=Array.from({length:1000},(_,i)=>i).filter(prime);
function trial(n){if(n%2===0)return n===2;for(let i=3;i*i<=n;i+=2)if(n%i===0)return false;return true;}
function mr(n,a=2n){
 n=BigInt(n);if(n%2n===0n)return n===2n;let d=n-1n,s=0;
 while((d&1n)===0n){d>>=1n;s++}
 let v=1n;while(d){if(d&1n)v=v*a%n;a=a*a%n;d>>=1n}
 if(v===1n||v===n-1n)return true;for(let j=1;j<s;j++){v=v*v%n;if(v===n-1n)return true;}return false;
}
function scan(H){
 const E=ps.map(p=>[p,Uint8Array.from({length:p},(_,r)=>Number(H.every(h=>(r+h)%p!==0)))]);
 let W=1,R=[0];for(const [p,t] of E){if(p>31)break;R=R.flatMap(r=>Array.from({length:p},(_,i)=>r+i*W).filter(x=>t[x%p]));W*=p;}
 const ans={W,len:R.length,small:[],wheel:0,p97:0,p997:0,mr:0,allPrime:[]};
 for(let n=2;n<=31;n++)if(H.every(h=>trial(n+h)))ans.small.push(n);
 const T=E.filter(x=>x[0]>31),i97=T.findIndex(x=>x[0]>97);
 for(let z=0;z<=LIM;z+=W){for(const r of R){const n=z+r;if(n<=31||n>LIM)continue;ans.wheel++;
   let i=0;while(i<i97 && T[i][1][n%T[i][0]])i++;if(i!==i97)continue;ans.p97++;
   while(i<T.length&&T[i][1][n%T[i][0]])i++;if(i!==T.length)continue;ans.p997++;
   if(!H.every(h=>mr(n+h)))continue;ans.mr++;
   if(H.every(h=>trial(n+h)))ans.allPrime.push(n);
 }}
 return ans;
}
const ans=[scan(H),scan(H2)];
const expected=[{"W":200560490130,"len":453600,"small":[],"wheel":22616606,"p97":377481,"p997":558,"mr":0,"allPrime":[]},{"W":200560490130,"len":453600,"small":[],"wheel":22616535,"p97":378908,"p997":585,"mr":0,"allPrime":[]}];
if(JSON.stringify(ans)!==JSON.stringify(expected))throw Error("replay mismatch");
```
