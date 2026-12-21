# The 19-site and 11-attempt bit bounds are sharp for independent wheel vetoes

[Hadamard](https://github.com/eliottcassidy2000/math/blob/e86235c4f1a6f8dfac0115e7100c1372c4e8c318/research/hadamard-gilbreath-allow-one-more-site-save-attempted-bits.md) found 68 fixed bits at 19 sites and 36 adaptive bits at 11 attempts on the hundred-panel Gilbreath fixture, charging full residue widths even for erased attempts. **These bounds are exact if each report rejects a candidate by its own divisibility veto only.** This restriction is substantive: the computation does not rule out a further saving by incompatible phases at two sites that separately pass. [Gauss's full CRT graph](https://github.com/eliottcassidy2000/math/blob/d46f1b9bf860aafdddf369ce2ff21c8698b67287/research/gauss-gilbreath-nineteen-site-full-consistency-exact-eight-banks.md) includes precisely that extra edge mechanism, while [Lagrange's prices](https://github.com/eliottcassidy2000/math/blob/14c2f632f766a0cd3105661358e48075d6fa9f2e/research/lagrange-gilbreath-bit-cost-at-middle-modulus-frontiers.md) optimize at a smaller modulus ceiling.

## Exact restricted search

At a site x with rank i, each prime factor q vetoes the rival iff some translated candidate location x+c_j−c_i is divisible by q. A composite therefore contributes the union of its prime masks, independent of exponents. At each site, a subset dynamic program keeps the smallest product for each obtainable mask. Discard any mask contained in another at the same site of no greater width: in the independent model this replacement improves or preserves every possible certificate. Ignore empty masks. Every nonempty report costs at least two bits (the parity check is automatic), so modulus at most 2²⁴ suffices for an overlap triangle of total width ≤28, and comfortably covers a strategy of worst overlap width ≤20. The proper factor catalog may include primes not valid throughout the observed panel; allowing any such extra mask is harmless for the lower bound, and the matching small moduli are valid.

The 1,276 surviving representatives give a graph on reports: join distinct sites when the union of their veto masks covers all 146 overlap rivals. Three reports tolerate one erasure iff they make a triangle. The least triangle weight is 28, witnessed by 435679 mod 31, 435733 mod 7871 and 435763 mod 799. The eight isolated panels then have their exact two-site width total 40 from [Heraclitus's width table](https://github.com/eliottcassidy2000/math/blob/7fbf40af45e12b094b94eb65125179c9c493db0e/research/heraclitus-gilbreath-physical-anchors-sharp-attempted-bit-cost.md), making 68. If the extra nineteenth site goes to an isolated panel instead, the overlap's two sites cost at least 33 and the isolated side spends at least 40−8+6=38. This cannot improve the bank.

For three adaptive attempts on the overlap, fix the first report A. If erased, the best continuation is either one sufficient report or a minimum-weight edge avoiding its physical site. If retained and not already sufficient, it needs a second distinct site B adjacent to A, with an alternate adjacent site C when B is erased. This branch pays the cheapest two neighbors at different sites. Charge the width of A plus the maximum of those branch costs. The exact minimum is 20, attained with the mod-19 first attempt in Hadamard's bank. The eight isolated components require at least two bits each along this chosen hard overlap branch, giving 36. If only two overlap attempts are allotted, the overlap alone must spend 33 on its erasure branch; together with at least 16 isolated bits it cannot improve 36. Hadamard's schedule attains the bounds accounting for an erasure outside the overlap too.

The [CRT/frieze compatibility comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/precision-simplex-cycle-frieze-gluing.md) identifies exactly which interaction we have left out. The [Gilbreath protected vetoes](https://github.com/eliottcassidy2000/math/blob/0fac64eec1b3a0da362a3f8821286c2f9721e9e1/research/gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) motivate the unary protection graph, and [Shannon's site/modulus frontier](https://github.com/eliottcassidy2000/math/blob/c4dedc3b209103cb6d05b69ce7afda05319842c1/research/shannon-gilbreath-hundred-panels-site-modulus-erasure-frontier.md) separates the width objective from the largest-modulus objective. This is a finite observer theorem, not a general Gilbreath bound.

## Replay

Take G from the [18-site replay](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md) through its definition.
```js
const scan=function(G){
G=G.filter(o=>o.p===435817||o.p===435859);
const X=[...new Set(G.flatMap(o=>o.S))].sort((a,b)=>a-b),MAX=2**24,Full=(1n<<146n)-1n;
function fac(x){const start=x,r=[];for(let q=3;q*q<=x;q+=2)if(x%q===0){r.push(q);while(x%q===0)x/=q;}if(x>1&&x<start)r.push(x);return r;}
const V=X.flatMap((x,i)=>{const M=new Map;let k=0;for(const o of G){const j=o.S.indexOf(x);for(const a of o.C){if(j>=0)for(const q of new Set(a.flatMap(z=>fac(x+z-a[j]))))M.set(q,(M.get(q)??0n)|(1n<<BigInt(k)));k++;}}
let F=new Map([[0n,1]]);for(const [q,v] of M)for(const [bm,m] of [...F]){const w=bm|v,t=m*q;if(t<=MAX&&t<(F.get(w)??Infinity))F.set(w,t);}
const nd=[];for(const [s,m] of [...F].sort((a,b)=>a[1]-b[1]))if(s){const w=Math.ceil(Math.log2(m));if(!nd.some(b=>b.w<=w&&(b.s|s)===b.s))nd.push({x,i,s,m,w});}return nd;
}).sort((a,b)=>a.w-b.w);
let best=28,won=[];const adj=V.map(()=>[]),pv=V.map(()=>[]);let pairs=[];for(let j=0;j<V.length;j++)for(let i=0;i<j;i++){const a=V[i],b=V[j]; if(a.i===b.i||a.w+b.w+2>28||(a.s|b.s)!==Full)continue;
 if(a.w+b.w<=20)pairs.push([a,b]);pv[i].push(b);pv[j].push(a);
 const x=adj[i],y=adj[j];let u=0,v=0;while(u<x.length&&v<y.length){if(x[u]===y[v]){const c=V[x[u]],n=a.w+b.w+c.w;if(n<=best){if(n<best){won=[];best=n;}won.push([a,b,c].map(d=>[d.x,d.m,d.w]));}u++;v++;}else if(x[u]<y[v])u++;else v++;}adj[j].push(i);
}
pairs.sort((a,b)=>a[0].w+a[1].w-b[0].w-b[1].w);
let ad=20,aw=[];for(let i=0;i<V.length;i++){const a=V[i];let spare=pairs.find(b=>b.every(z=>z.i!==a.i));const solo=V.find(z=>z.i!==a.i&&z.s===Full);
let y=Math.min(spare?spare[0].w+spare[1].w:Infinity,solo?.w??Infinity);
let z=0;if(a.s!==Full){const L=pv[i].sort((b,c)=>b.w-c.w);if(!L.length)continue;const alt=L.find(b=>b.i!==L[0].i);if(!alt)continue;z=L[0].w+alt.w;}
const w=a.w+Math.max(y,z);if(w<=ad){if(w<ad){ad=w;aw=[];}aw.push([a.x,a.m,a.w,y,z]);}
}
return [V.length,best,won,ad,aw];
};
const out=scan(G);
if(out[0]!==1276||out[1]!==28||!out[2].length||out[3]!==20||!out[4].length)
 throw Error("unary width optimum changed");
```
