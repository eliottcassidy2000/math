# Candidate complete price diagram for a weighted parity triangle

Let a≥b>0 price the two vertex colors, c price their XOR, and e≥1 be the number of permitted wrong answers. The [one-error price diagram](https://github.com/eliottcassidy2000/math/commit/2a8fcbd9d75eca4a1c1be108161625983c079918) is known, and the [all-error switching range](https://github.com/eliottcassidy2000/math/commit/3293ffd610882ba732a9f3c7c277a9be7d3796a3) is sharp. The following candidate for the entire remaining interval a≤c≤a+b is an upper bound:
```
min((2e+1)c, max(2ea+c, 2ea+3b, (e+1)a+(2e+1)b)).
```
It agrees with exact minimax for every integer 1≤b≤a≤10, a≤c≤a+b, and 1≤e≤4 (1,100 instances). **Equality outside the proved regimes is conjectural.**

## Why these three corners

Either use repeated direct XOR, or query the expensive bit until its tally reaches e/e or either count reaches e+1. In the tie branch all lies are spent; one XOR finishes at total 2ea+c. Otherwise minority count ℓ≤e−1 reveals how many lies were spent; query the cheap bit by majority using 2(e−ℓ)+1 copies. The total in that branch is affine in ℓ, so only ℓ=0 and ℓ=e−1 determine its worst case. No claim is made that querying distinct types early cannot improve an arbitrary price instance.

At c≤a, direct repeats are optimal by considering only the two inputs that differ at the expensive color: all distinguishing queries cost at least c. At c≥a+b the gap query can be replaced by asking both colors and taking their XOR; each incorrect synthesized XOR consumes at least one lie, and the replacement cannot increase price. Thus the pure color solution is optimal there. This leaves only the central interval, even for arbitrarily many lies.

## Exact replay

The exhaustive minimax state stores the two observed reply counts per type, rechecks the four consistent inputs, and stops when the target is determined. If a given answer count already exceeds e, only the opposing actual query value can remain possible; deterministic predictable queries cannot help in the worst case, so they can be omitted.

```js
const opt=(w,e)=>{const v=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]],M=new Map;function q(a){const k=a.join('');if(M.has(k))return M.get(k);let g=0;for(const b of v){let d=0;for(let j=0;j<3;j++)d+=a[2*j+1-b[j]];if(d<=e)g|=1<<b[2]}if(g!=3)return 0;let best=Infinity;for(let j=0;j<3;j++){if(Math.max(a[2*j],a[2*j+1])>e)continue;let x=a.slice(),y=a.slice();x[2*j]++;y[2*j+1]++;best=Math.min(best,w[j]+Math.max(q(x),q(y)))}M.set(k,best);return best}return q([0,0,0,0,0,0])};
let cases=0;
for(let e=1;e<=4;e++)for(let a=1;a<=10;a++)for(let b=1;b<=a;b++)for(let c=a;c<=a+b;c++){
 const pred=Math.min((2*e+1)*c,Math.max(2*e*a+c,2*e*a+3*b,(e+1)*a+(2*e+1)*b));
 if(opt([a,b,c],e)!==pred)throw Error([a,b,c,e]);
 cases++;
}
console.log(cases);
```
