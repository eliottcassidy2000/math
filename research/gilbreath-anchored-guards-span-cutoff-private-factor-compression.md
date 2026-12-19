# Anchored guards: no large departure, exact compression by repeated factors

For a block of actual consecutive odd primes [a,b], a selected odd guard prime covers its multiples among omitted odd integers and may not divide any required prime. The anchored modulus is twice the product of the selected primes. A guard is *private* on a block if it divides just one omission. Write H=(b−a)/2 and let Q be the largest eligible prime dividing two or more omissions, or zero if none.

## Span ceiling for a dropped guard

Extend an actual prime block to [a,b]. No guard from the old minimum that is larger than Q can disappear from the new minimum. More generally, an old guard p that is private on the full block can disappear only if its former sole site acquires a larger guard q that repeats in the full block.

Proof: the sole site x of p was covered by no other old guard, since otherwise old minimality would discard p. In the new minimum let q cover x if p disappears. If q<p, the old solution could have replaced p by q, contradicting optimality. Thus q>p. If q is private in the full block, replacing q by p improves the new optimum. So q repeats. Old choices remain legal because any old guard divided a composite smaller than all newly required primes. This proves the claim. Two distinct eligible odd multiples of q differ by at least 2q, and the odd omissions lie in [a+2,b−2], so Q≤H−2. In particular the prime-product loss from freezing the old optimum is bounded by the product of old selected primes at most Q. This follows by taking the union of the old and new guards and is independent of the height of the start for any fixed span.

## Exact compression

There are only two classes of eligible factors: repeat factors and private factors. Choose any subset S of repeat factors. For each omission not hit by S, take its least eligible private factor; if none exists, reject S. This gives the cheapest full guard set whose repeat part is S: the private choices cannot interact because their supports are disjoint. Minimize over S and multiply by 2. After factoring, the state count is at most 2^r for r repeat factors, not 2^u for u distinct eligible factors. A left-to-right variant keeps only repeat factors having occurrences both before and after the current cut: branch on their selection at the first occurrence, pay for uncovered sites with the private minima, then forget selected status after the final occurrence. States with identical active selections can be merged at the smaller product because their future constraints coincide.

For the cold append [87643,87721] to [87643,87739], the distinct eligible factors grow from 50 to 58, but the interacting count is 8 to 10. Q rises from 23 to 37. These examples recover the [exchange minima](https://github.com/eliottcassidy2000/math/blob/79f64ef737ceb511639063fb9c2ed02f2e2801ee/research/gilbreath-anchored-guard-exchange-components-and-lock-penalty.md) without enumerating single-site alternatives and do not certify the prime-2 wall.

```js
function pf(n) {
  const f=[];
  for(let p=2;p*p<=n;p++)if(n%p===0){f.push(p);do{n/=p}while(n%p===0);}
  if(n>1)f.push(n);
  return f;
}
function compressed(a,b) {
  const rows=[], req=new Set();
  for(let n=a;n<=b;n+=2){
    const f=pf(n);
    if(f.length===1&&f[0]===n)req.add(n);else rows.push(f);
  }
  if(!req.has(a)||!req.has(b))throw Error("nonprime endpoint");
  const F=rows.map(f=>f.filter(p=>!req.has(p)));
  const freq=new Map();
  for(const f of F)for(const p of f)freq.set(p,(freq.get(p)??0)+1);
  const R=[...freq].filter(([p,d])=>d>1).map(([p])=>p);
  const privateMin=F.map(f=>f.find(p=>freq.get(p)===1));
  let best=null;
  function walk(i,s,m){
    if(best!==null&&m>=best)return;
    if(i===R.length){
      for(let j=0;j<F.length;j++)if(!F[j].some(p=>s.has(p))){
        if(privateMin[j]===undefined)return;
        m*=BigInt(privateMin[j]);
        if(best!==null&&m>=best)return;
      }
      best=m;return;
    }
    walk(i+1,s,m);
    s.add(R[i]);walk(i+1,s,m*BigInt(R[i]));s.delete(R[i]);
  }
  walk(0,new Set(),2n);
  return [String(best),R.length,freq.size,Math.max(0,...R)];
}
const examples=[
 [29,47,"30"],[29,53,"42"],
 [6053,6113,"399233187210"],[6053,6121,"7367667000330"],[6053,6131,"11577762429090"],
 [87643,87721,"36794026181721270"],[87643,87739,"4127184462494339610"]
];
for(const [a,b,want] of examples){
 const z=compressed(a,b);
 if(z[0]!==want)throw Error(JSON.stringify({a,b,want,z}));
}
```
