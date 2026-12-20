# Mixed one-fold and two-fold switches: span 80 and an actual prime witness

The [one-fold shared-gap cube](https://github.com/eliottcassidy2000/math/blob/36131bb43ba8fceb4acd766a76dfb5c3647d0257/research/littlewood-gilbreath-two-independent-selector-minimum-span.md) and [two-fold guarded swaps](https://github.com/eliottcassidy2000/abstract-structures/blob/10c58f0d1244223846992e6506bc2d7fe767fcb9/abstract-concepts/erdos935-fourth-binary-phase-gap-guarded-gilbreath.md) can share one physical gap. The least span for all four masks to be locally admissible in this mixed geometry is **80**. One of those masks occurs on actual consecutive primes at start **7054858469**. The other three do not occur in windows ending at most at 10 billion. At the same cutoff neither [the identical two-fold span-104 pair nor the mixed two-fold span-170 pair](https://github.com/eliottcassidy2000/math/blob/697d4d1882f5a79cbd79ddfc5722095f10440f14/research/riemann-gilbreath-two-guarded-switches-wheel-floor.md) occurs.

## Model and exact local floor

Join (g,g±e,g∓e,g) to (g,m,s±d,s∓d,m,h) along the shared g, with 0<e<g, s>d>0, s=m±2d, g,h in {m−2d,m+2d}. The first bit disappears after one fold since its neighboring gaps agree; the second disappears after two by the guard condition, regardless of changing the first bit. Its first fold still distinguishes its orientations. The total span is 4g+2(m+s)+h, and the parity condition is that every gap be even.

The finite wheel replay below checks every template of span ≤80. There are ten prime sites per mask, so primes 2,3,5,7 suffice; checking 11 and 13 is harmless. The unique minimizing parameters are (g,m,s,d,h,e)=(8,12,8,2,8,2). The anchors are (0,8,24,32,44,60,72,80), and the optional sites are 14/18 and 50/54. The two first folds are (2,4,2,4,6,4,2,4) and (2,4,2,4,2,4,6,4); both second folds are seven 2s. Early starts at 2,3,5,7 do not give a compatible first four-gap switch (directly inspect their first four gaps), so an actual full mixed cube cannot evade the local floor via a small prime equal to a wheel divisor.

```js
function cards(max){
 const out=[];const pp=[2,3,5,7,11,13];
 const mk=(g,m,s,d,h,e)=>Array.from({length:4},(_,j)=>{const f=j&1?e:-e,v=j&2?d:-d;const gaps=[g,g+f,g-f,g,m,s+v,s-v,m,h],a=[0];for(const y of gaps)a.push(a.at(-1)+y);return a;});
 for(let m=2;m<=max;m+=2)for(let d=2;d<=max;d+=2)for(const s of [m-2*d,m+2*d])if(s>d)
 for(const g of [m-2*d,m+2*d])for(const h of [m-2*d,m+2*d])if(g>0&&h>0&&4*g+2*(m+s)+h<=max)
 for(let e=2;e<g;e+=2){const O=mk(g,m,s,d,h,e);if(O.every(x=>pp.every(p=>new Set(x.map(y=>y%p)).size<p)))out.push({g,m,s,d,h,e,span:O[0].at(-1),O});}
 return out.sort((a,b)=>a.span-b.span);
}
console.log(cards(80));
```

## Actual windows, not just occupied residue classes

At span 80, there were 97 starts with all anchors prime through 10 billion. Only seven also put exactly one prime in each candidate pair, before checking the rest of the physical interval. Their mask counts (low-low, high-low, low-high, high-high) were (3,3,0,1). All but the first indicated valid start contain another intervening prime. The closed interval starting at x=7054858469 has prime offsets exactly (0,8,14,24,32,44,50,60,72,80). This last statement can be checked by trial-dividing all 81 integers.

The corresponding 104 and 170 templates had 2 and 14 exact anchor hits respectively, and none with exactly one prime per candidate pair. In the 104 case the starts were 5,511,397,673 and 6,713,500,883, with just one of four optional sites prime at each (offsets 26 and 78 respectively).

```js
function guarded(N, span, anchor, choices){
 const holes=Array.from({length:span/2},(_,i)=>2*i+2).filter(h=>!anchor.includes(h)&&!choices.flat().includes(h));
 const marks=new Uint8Array(Math.floor(Math.sqrt(N))+1),ps=[];
 for(let p=2;p<marks.length;p++)if(!marks[p]){ps.push(p);for(let j=p*p;j<marks.length;j+=p)marks[j]=1;}
 const M=510510,pw=ps.slice(0,7),rs=[];
 for(let x=1;x<M;x+=2)if(pw.every(p=>anchor.every(h=>(x+h)%p)))rs.push(x);
 const first=ps.slice(7,62).map(p=>{const bad=new Uint8Array(p);for(const h of anchor)bad[(p-h%p)%p]=1;return [p,bad];});
 const floor=first.at(-1)[0];
 function prime(n){if(n<2)return false;for(const p of ps){if(p*p>n)break;if(n%p===0)return false;}return true;}
 const nLoops=Math.ceil(N/M),stats={N,span,wheel:rs.length,anchor:0,oneEach:0,found:Array(4).fill(0),hits:Array(4).fill(0),firstExtra:Array(4).fill(0)};
 function check(x){
   if(!anchor.every(h=>prime(x+h)))return;
   stats.anchor++;
   let mask=0;
   for(let j=0;j<choices.length;j++){
     const [a,b]=choices[j].map(h=>prime(x+h));
     if(a===b)return;if(b)mask|=1<<j;
   }
   stats.oneEach++;stats.hits[mask]++;
   const k=holes.find(h=>prime(x+h));
   if(k!==undefined){if(!stats.firstExtra[mask])stats.firstExtra[mask]=[x,k];return;}
   if(!stats.found[mask]||x<stats.found[mask])stats.found[mask]=x;
 }
 for(let x=2;x<=floor&&x+span<=N;x++)check(x);
 for(const z of rs){
  const live=new Uint8Array(nLoops);
  for(const [p,bad] of first)for(let u=0,at=z%p;u<p;u++,at=(at+M)%p)
   if(bad[at])for(let v=u;v<nLoops;v+=p)live[v]=1;
  for(let u=0;u<nLoops;u++)if(!live[u]){
    const x=z+u*M;if(x>floor&&x+span<=N)check(x);
  }
 }
 return stats;
}
const N=10_000_000_000;
console.log(guarded(N,80,[0,8,24,32,44,60,72,80],[[14,18],[50,54]]));
console.log(guarded(N,104,[0,8,20,36,48,56,68,84,96,104],[[26,30],[74,78]]));
console.log(guarded(N,170,[0,14,20,48,54,68,98,126,156,170],[[30,38],[104,120]]));
```

The sieve marks base indices at primes up through its threshold, then trial-divides every retained anchored window. Starts at or below the largest preliminary divisor are tested directly so no prime is confused with one of its divisors. The limits exclude only the displayed templates, not other spans. One actual mixed witness does not realize all four choices, and the construction concerns interior folds, not the leading ones.
