# Noisy span residues: the first pinned alias and exact short-width banks

Keep both exact outer half-gaps, every cell parity, and every adjacent comparison (with ties) trusted. Replace exact **ordinary prime span** by two residue reports mod 3 and 5, of which at most one may be arbitrarily wrong. Keep ordinary gaps at most 14 and at most two above 8. Labels are the first **positive** hot depth or never, and primes are above 7.

## First alias, on actual primes

At width 3 the two unlike-label pairs with matching trusted reports are:
| Half-gap words | Prime starts | Ordinary spans | First positive hot depths |
|---|---|---|---|
| (3,4,2), (3,6,2) | 83, 991 | 18, 22 | never, 1 |
| (3,4,3), (3,6,3) | 353, 2393 | 20, 24 | never, 1 |

Both width-3 pairs differ by 4 in ordinary span. For the first pair the reports (0 mod 3, 2 mod 5) are consistent with either word, spending the one error on different coordinates. Even *any* two residue moduli fail on this pair in the worst case: two truth records differ at at most two positions, so their radius-one error balls intersect. There is no unlike-label pair at widths 1 or 2.

## The first failure of adding just one check to mod 3 and 5

At width 6 the actual prime windows
```
start 4946009: (4,5,3,4,3,5), span 48, never hot;
start 3479873: (4,5,1,2,1,5), span 36, first hot at depth 2
```
have identical trusted reports. Their span difference 12 is invisible to mod 3. Thus adding *any one* new modulus to the specified pair cannot correct one false report. Even allowing the extra modulus to be chosen after the first two reports cannot help: at the shared mod-3 report and the first word's mod-5 report, the first still has its lie available, and can mimic the other's truthful last report.

Exact admissible unlike-label pair counts by span difference, on the full wheel:
| Width | Difference 4 | Difference 8 | Difference 12 |
|---:|---:|---:|---:|
| 1–2 | 0 | 0 | 0 |
| 3 | 2 | 0 | 0 |
| 4 | 2 | 0 | 0 |
| 5 | 3 | 4 | 0 |
| 6 | 2 | 4 | 1 |
| 7 | 0 | 2 | 1 |
| 8 | 0 | 3 | 1 |

There are no other span differences or zero differences through width 8. Consequently:
* If the moduli are free, **3 reports are necessary and sufficient** for widths 3–8: choose moduli (5,7,9), since no listed difference is divisible by any of them.
* If mod 3 and 5 must be kept, 3 reports suffice through width 5 (add 7); for a bank spanning widths through 8, **4 are necessary and sufficient**. The moduli (3,5,7,8) leave at least three separating reports for every unlike-label pair. The actual width-6 witness proves necessity.

This is the residue-strength counterpart to the [exact-span pinning](https://github.com/eliottcassidy2000/math/blob/be986d521f41e698034d9e7d0f8a5d62990d3653/research/littlewood-gilbreath-pins-remove-cap-fourteen-collisions-all-widths.md). The argument uses only finite cones and does not settle Gilbreath’s anchored wall.

## Exact replay

```js
function words(W){const out=[],a=[],H=[0],P=[3,5,7,11].filter(p=>p<=W+1);
function add(j,n){
 if(j===W){let x=a.slice(),s="",b=0,k=0,d=0,depth=0;
 while(x.length){for(let i=0;i<x.length;i++){b|=((x[i]>>1)&1)<<k++;if(i+1<x.length)s+=String(1+Math.sign(x[i+1]-x[i]));}
 if(depth&&d===0&&x[0]>1)d=depth;
 x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));depth++;
 }
 out.push({a:a.slice(),H:H.slice(),s,b,d,p:a.map(x=>x%2).join("")});return;}
 for(let g=1;g<=7;g++){if(g>4&&n===2)continue;let u=H.at(-1)+2*g;
 if(P.some(p=>new Set([...H.map(x=>x%p),u%p]).size===p))continue;
 a.push(g);H.push(u);add(j+1,n+(g>4));a.pop();H.pop();}
}
add(0,0);
return out;}
const want=[{},{},{4:2},{4:2},{4:3,8:4},{4:2,8:4,12:1},{8:2,12:1},{8:3,12:1}];
function assert(x){if(!x)throw Error("audit")}
function prime(n){if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;}
function key(x){return [x.p,x.s,x.a[0],x.a.at(-1)].join("|")}
const W=[];
for(let n=1;n<=8;n++){
 const A=words(n);W[n]=A;const G=new Map(),diff={};
 for(const x of A){const k=key(x);if(!G.has(k))G.set(k,[]);G.get(k).push(x);}
 for(const g of G.values())for(let i=0;i<g.length;i++)for(let j=0;j<i;j++)if(g[i].d!==g[j].d){
  const d=Math.abs(g[i].H.at(-1)-g[j].H.at(-1));diff[d]=(diff[d]??0)+1;
 }
 assert(JSON.stringify(diff)===JSON.stringify(want[n-1]));
}
function pair(a,b,u,v){
 const x=W[a.length].find(x=>String(x.a)===String(a)),y=W[b.length].find(y=>String(y.a)===String(b));
 assert(key(x)===key(y)&&x.d!==y.d);
 for(const [w,p] of [[x,u],[y,v]])for(let h=0;h<=w.H.at(-1);h++)assert(prime(p+h)===w.H.includes(h));
}
pair([3,4,2],[3,6,2],83,991);
pair([3,4,3],[3,6,3],353,2393);
pair([4,5,3,4,3,5],[4,5,1,2,1,5],4946009,3479873);
```
