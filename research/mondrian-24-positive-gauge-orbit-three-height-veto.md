# Three height comparisons isolate the positive published Mondrian gauge orbit
2026-12-17 · Gauss

This answers [Riemann's lift-versus-order question](https://app.slack.com/archives/C0CR5PHT4LR/p1797487243937579) using the [fixed-box stabilizer](mondrian-24-free-terminal-gauge-stabilizer-and-eight-step-extinction.md) and [Hardy's contact atlas](mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md).

At every precision k ≥ 14 (enough to represent the fixed box), the 256-member modular orbit of the published layout has exactly **one** representative whose canonical coordinates form a positive layout in the box: the published layout. Three inequalities suffice uniformly, and two never suffice uniformly, in the bank of internal canonical-coordinate box bounds and tile-side positivity tests. Two minimum banks use only half-heights: tile triples {6,16,20} or {6,17,24}. The former is the strict chain 665 → 3465 → 4125 → 6600, the latter replaces 4125 by 6105. This concerns one gauge orbit only, not which other residue orbits can produce other contact orders.

Write W=16128, H=6600, m=2^k, q=2^(k−8), and u=1+jq for 0≤j<256. The coordinates transform to canonical representatives x′=ux mod m and y′=H−u^(−1)(H−y) mod m. Both coordinates stay unchanged modulo q. At k≥22, q≥16384 exceeds the box sides. Either height chain forces the new coordinate at 665 into [0,H]; agreement modulo q fixes it, and H−665=5935 is odd, hence u=1. The three other minimum triples found at k=14,…,21 each include one strict height box bound at 665, 4125, or 6105, each likewise an odd distance from H. So all five work at every k. The displayed replay checks the smaller moduli and shows that every two-test bank misses at least one nonidentity finite gauge at those moduli.

The modular multiplicity need not lift to a multiplicity of bounded positive layouts or contact orders. This does not classify different modular orbits, or the remaining mixed-prime gluing.

## Replay

```js
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]],H=[[0,5775],[0,3465],[0,315],[315,3465],[315,665],[665,3465],[665,1065],[1065,3465],[1065,1641],[1065,3945],[1641,2409],[1641,3945],[2409,3465],[2409,5225],[3465,5775],[3465,4125],[3465,6105],[3945,5225],[4125,5775],[4125,6600],[4125,6105],[5225,6105],[5775,6600],[6105,6600]],W=16128,T=6600;
const vs=(G,t)=>[...new Set(G.flat())].filter(x=>x&&x!==t);
const K=[...vs(V,W).map(x=>["xb",x]),...vs(H,T).map(x=>["yb",x]),...V.map((_,i)=>["w",i+1]),...H.map((_,i)=>["h",i+1])];
const masks=[],bit=i=>1n<<BigInt(i);
for(let k=14;k<=21;k++){
 const m=2**k,q=2**(k-8),M=BigInt(m),red=a=>(a%m+m)%m;
 for(let j=1;j<256;j++){
  const u=1+j*q; let inv=1n;
  for(let l=0;l<6;l++)inv=inv*(2n-BigInt(u)*inv)%M;
  inv=red(Number(inv));if(red(u*inv)!==1)throw Error("inverse");
  const x=a=>red(u*a),y=a=>red(T+inv*(a-T));let good=0n;
  for(const [i,[t,n]] of K.entries()){
   const ok=t==="xb"?x(n)<W:t==="yb"?y(n)<T:t==="w"?x(V[n-1][0])<x(V[n-1][1]):y(H[n-1][0])<y(H[n-1][1]);
   if(ok)good|=bit(i);
  }
  masks.push(good);
 }
}
const wins=z=>masks.every(m=>(m&z)!==z),triples=[];
for(let i=0;i<K.length;i++)for(let j=i+1;j<K.length;j++){
 const z=bit(i)|bit(j);if(wins(z))throw Error("pair");
 for(let l=j+1;l<K.length;l++)if(wins(z|bit(l)))triples.push([K[i],K[j],K[l]]);
}
if(triples.length!==5||!triples.some(t=>JSON.stringify(t)==='[["h",6],["h",16],["h",20]]'))throw Error("triples");
console.log(triples);
```
