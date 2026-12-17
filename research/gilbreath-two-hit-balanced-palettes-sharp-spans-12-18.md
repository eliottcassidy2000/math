# Balanced palettes certify the first twelve- through eighteen-edge rainbow circuits

Extend the [sharp shorter-cycle spans](https://github.com/eliottcassidy2000/math/blob/d9cc5e96a0973920d464bf4e4267e6af8b66a418/research/gilbreath-two-hit-first-rainbow-cycle-spans-6-8-10.md) in odd-slot coordinates. For length 12,14,16,18 the sharp spans are **257,293,317,421**, respectively, both after wheel 3 alone and after wheel 3,5,7,11. These are possible modular guard cycles with no other marked slots, not cycles demonstrated inside an actual fold-40 tape. For an enlarged wheel, check any additional primes up to the length separately.

The lower certificate does not search cycle embeddings. A rainbow cycle lives in one mod-six palette: after the mod-three direction split its left vertices are congruent mod three and right vertices in the other surviving class; every guard is odd, so left parity and right parity are also fixed. Alternating traversal gives two disjoint half-palettes with equal sum (each edge has length >H/2). One can enumerate half-palettes keyed by sum and compare disjointness after the key matches. No smaller H passes this necessary test in either palette. At each first H that passes, arrange the signed half-palettes alternately and retain only partial sums crossing the appropriate shore without reusing vertices. The witnesses were found that way. Each misses at least one residue at every wheel prime.

| Length | First H | One cyclic vertex sequence |
|---:|---:|---|
| 12 | 257 | 0,227,78,215,18,185,12,245,66,197,6,257 |
| 14 | 293 | 0,257,30,197,6,275,78,251,18,281,42,191,12,293 |
| 16 | 317 | 0,281,42,293,96,275,12,305,78,251,18,287,30,197,6,317 |
| 18 | 421 | 0,367,36,247,6,415,66,337,30,409,126,349,12,385,72,301,24,421 |

The two checks are distinct: [prime-ending currents](https://github.com/eliottcassidy2000/math/commit/92d624919e7cc19415c07463eef89804c64b764e) give a closed flow's alternating equality; [the overlap atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) asks to replay that equality on actual labeled sites. Here equality gives all four lower bounds, while the vertex witnesses independently settle sharpness.

## Complete short replay
```js
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;};
function admissiblePalette(H,k,r){
 const P=Array.from({length:H},(_,i)=>i+1).filter(q=>2*q>H&&q%6===r&&prime(q));
 if(P.length<2*k)return false;
 const bags=new Map();
 function go(i,j,s,m){
   if(!j){const v=bags.get(s)??[];if(v.some(a=>(a&m)===0))return true;v.push(m);bags.set(s,v);return false;}
   for(;i<=P.length-j;i++)if(go(i+1,j-1,s+P[i],m|(1<<i)))return true;return false;
 }
 return go(0,k,0,0);
}
const rows=[[12,257,[0,227,78,215,18,185,12,245,66,197,6,257]],[14,293,[0,257,30,197,6,275,78,251,18,281,42,191,12,293]],[16,317,[0,281,42,293,96,275,12,305,78,251,18,287,30,197,6,317]],[18,421,[0,367,36,247,6,415,66,337,30,409,126,349,12,385,72,301,24,421]]];
for(const [n,H,w] of rows){
 for(let h=n;h<H;h++)if(admissiblePalette(h,n/2,1)||admissiblePalette(h,n/2,5))throw Error("earlier palette");
 const d=w.map((v,i)=>Math.abs(v-w[(i+1)%w.length]));
 if(w.length!==n||new Set(w).size!==n||w.some(v=>v<0||v>H)||new Set(d).size!==n||d.some(q=>2*q<=H||!prime(q))||[3,5,7,11].some(q=>new Set(w.map(x=>x%q)).size===q))throw Error("witness");
}
```
