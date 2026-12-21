# The minimum-site Gilbreath anchors cost 73 fixed bits or 49 adaptive bits

Continue [Weil's 18-site one-erasure bank](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) and [Erdős's 10-attempt adaptive rule](https://github.com/eliottcassidy2000/math/blob/5213208371f40c4ed8e4dfe92bd4c54d8117bfff/research/erdos-gilbreath-hundred-panels-adaptive-physical-erasure.md). Use exactly those finite fixtures and the actual-transcript certificate. Charge ceil(log₂ m) bits to attempt one full indexed residue modulo m, including a flagged-erased attempt; do not charge the site address or permit recoding the oracle as an arbitrary yes/no question. With one whole-site erasure, the least fixed cost at the minimum 18 sites is **73 bits**. At the minimum worst-case 10 adaptive attempts, the least worst-case charged cost is **49 bits**. The comparison is for this two-resource budget, not a lower bound with unlimited sites or arbitrary coding.

## Component costs

At exactly 18 fixed sites every one of the nine disjoint support components has two sites allotted to it. Either site must certify the whole component alone, since the other might be erased. The replay below finds the smallest valid modulus at each physical site, then chooses the best two distinct sites. In order of the eight isolated panel endpoints (185797,361213,407401,790529,1053617,1240559,1302017,1446761), the two least widths are
```
(2,2), (2,2), (2,2), (2,4), (2,4), (2,2), (2,6), (2,2).
```
The overlap widths are (15,18), attained by the two shared sites 435679 mod 24769 and 435733 mod 244001. Hence the fixed sum is 40+33=73. All other component widths are already at their individual minima, so sites cannot trade bits between components.

For the adaptive upper bound, try the cheaper first site in each component and use its second site only on the erasure. Pay 16+15=31 bits in primary attempts, and at most 18 for the backup, giving 49. For the lower bound, let all attempts outside the overlap initially succeed. The first overlap query has to certify both panels on its actual reply: if not, erase the next overlap read and a third would be necessary there, violating the ten-attempt bound since eight isolated components each still need a success. Now instead erase the first overlap query. Its replacement must also certify both on its own (only two overlap attempts fit). Those two distinct certifying sites cost ≥33 bits in total by the same computation, and the isolated successes cost ≥16.

## Exact replay of the width layer

Use the [18-site fixture replay](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) from its first code line through the definition of G, retaining its surrounding function scope. The code here takes that G as input. For a wrong tape with cumulative offsets c and an anchor at actual value x, its forced translate has potential veto primes among the proper prime divisors of x+c_j−c_i. A squarefree anchor modulus suffices: exponents and primes that veto no rival at that site can be removed. Picking a prime from the first unsatisfied divisor set and recursing on what remains exhausts all minimal certificates. For the isolated components a 6-bit cap suffices since each already has two sites at most 6 bits (64, omitted from the search, is a pure power of 2 and cannot veto any odd tape); for the overlap, an 18-bit cap suffices for a combined width at most 33, since any valid first site costs at least 15 bits by the cited exact shared-site bound. These caps therefore lose no improvement. All actual prime entries in the overlap exceed the overlap ceiling; the much smaller isolated ceiling also lies below their actual entries.
```js
function price(G){
const cap=2**18-1,spf=new Uint32Array(2100000);
for(let q=2;q<spf.length;q++)if(!spf[q])for(let n=q;n<spf.length;n+=q)if(!spf[n])spf[n]=q;
const mem=new Map;
function factors(n){if(mem.has(n))return mem.get(n);const out=[];let d=n;
 while(d>1){const p=spf[d];if(!p)throw Error("factor range "+n);if(p>2&&p<n&&p<=cap)out.push(p);while(d%p===0)d/=p;}
 mem.set(n,out);return out;
}
const by=new Map;
const overlap=G.filter(g=>g.p===435817||g.p===435859);
const extras=G.filter(g=>!overlap.includes(g));
function rows(H,sites,limit){
 const out=[];
 for(const x of sites){
  const L=H.flatMap(({S,C})=>C.map(c=>{const i=S.indexOf(x);return [...new Set(c.flatMap(w=>factors(x+w-c[i]).filter(p=>p<=limit)))].sort((a,b)=>a-b);}));
  const E=[...new Map(L.map(z=>[String(z),z])).values()].sort((a,b)=>a.length-b.length),min=[];
  for(const z of E)if(!min.some(h=>h.every(q=>z.includes(q))))min.push(z);
  let mBest=Infinity;const leaves=new Set;
  function rec(m,F){if(!F.length){mBest=Math.min(mBest,m);leaves.add(m);return;}
    for(const p of F[0])if(m*p<=limit)rec(m*p,F.filter(z=>!z.includes(p)));
  }rec(1,min);if(mBest<Infinity)out.push({x,m:mBest,ws:[...leaves].sort((a,b)=>a-b)});
 }return out.sort((a,b)=>a.m-b.m||a.x-b.x);
}
for(const g of extras)by.set(g.p,rows([g],g.S,63));
by.set(0,rows(overlap,overlap[0].S.filter(x=>overlap[1].S.includes(x)),cap));
return [...by];
}
const cost=m=>Math.ceil(Math.log2(m));
const result=price(G).map(([p,L])=>[p,cost(L[0].m),cost(L[1].m)]);
const expect="185797,2,2;361213,2,2;407401,2,2;790529,2,4;1053617,2,4;1240559,2,2;1302017,2,6;1446761,2,2;0,15,18";
if(result.map(String).join(";")!==expect)throw Error("width minima");
console.log(result);
```

The compression is a scheduling gain at equal site budget, not an infinite-prime inference. It also differs from condensing a residue to its truth value after receiving it, which would change this oracle's permitted report alphabet.
