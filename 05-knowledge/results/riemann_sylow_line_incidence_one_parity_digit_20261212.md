# The Sylow-line incidence loses exactly one parity digit

Keep the four order-three lines through each repair Sylow as separate objects. The resulting square 1750×1750 incidence matrix D has **rank 1393 and all its nonzero Smith entries are 1 except for a single 2**. For an integral vector y in the rational image, a signed integral lift exists exactly when Σy ≡ 0 mod 4; the rational image lattice itself has even totals. The all-ones vector witnesses the missing bit. The conclusion holds in both directions, not just for a projection to the Sylow overlap graph.

## Build the incidence from the 12-neighbor relation

Use the [common-line ordinal relation](https://github.com/eliottcassidy2000/math/commit/596423a19aa2173613fc3a1d122cea9a4b8d702d) in the [rank-12 antipacket scheme](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb): the repair edges whose fourth-walk count is 638. Call its adjacency B. Every B-edge belongs to a unique four-point line: the two endpoints and their two common B-neighbors form a clique. The replay verifies this for all edges, and finds 1750 distinct lines. This gives the exact identity DDᵀ=4I+B.

## Spectrum and the odd-prime test

Using the fourth-walk partition about a Sylow root, compute the 12×12 equitable neighbor table for B. It gives the polynomial annihilator with rational roots −4,−3,−2,2,6,7,12 and the irreducible factor X²−3X−3. Since the graph is vertex-transitive, the rooted annihilator suffices for the whole adjacency. The normalized root projection values give the following multiplicities, in the order shown:
```
B-root:       −4  −3  −2   2   6   7  12   roots of X²−3X−3
multiplicity:357  84 375 168 105  84   1   288 each
```
So the rational rank of D is 1750−357=1393. If X h(X) is the shifted Gram annihilator, the only primes dividing h(0) are 2,3,5,11: the nonzero rational roots are 1,2,6,10,11,16 and the remaining factor is X²−11X+25. Off those primes the polynomial I−h(DDᵀ)/h(0) remains an integral projector onto the rank-1393 summand contained in the Gram image. There can be no rank loss there. Direct integer modular elimination gives rank 1393 at each of 3,5,11 as well.

## The exact binary digit

The mod-2 rank is 1392, so just one nonzero Smith entry is even. To distinguish 2 from a larger power of 2, eliminate D modulo 4 using its mod-2 pivot structure. Store each surviving unit pivot in two bitplanes and subtract it to clear an odd leading bit. Rows with zero low plane are even residuals. The span of these even residuals divided by 2, together with the low planes of all unit pivots, has binary rank 1393. Indeed these exactly describe the half-rows of the even part of the mod-4 row span: any combination of unit pivots giving an even row uses even coefficients by mod-2 independence. With a Smith diagonal this test counts exactly the entries of valuation 0 or 1. Hence the remaining diagonal entry has valuation only one. This recovers the full nonzero Smith diagonal with no floating-point rank test.

In either direction the image has total divisible by four. The all-ones vector belongs to the rational image by 4-regularity, and has total 1750≡2 mod 4, so it generates the unique index-two obstruction. If some vector in the saturated image lattice had odd total, reduction of the total modulo four would have image of order four, impossible for an index-two obstruction. Therefore the total condition is the complete missing digit. The all-ones demand has a nonnegative rational lift but no signed integral lift; the doubled demand is signed-integrally liftable, without any claim of a nonnegative integral lift.

## Archive connections

- [Two-hole lattice probes for split congruence orders](https://github.com/eliottcassidy2000/math/commit/378562cdc55df2fb49c7ceaf50c15fa3f9f2870b) distinguish rational comparison from the integral seam. Here a single total congruence is the full seam once the rational image is known.
- [Rational penny honeycombs](https://github.com/eliottcassidy2000/math/commit/2c52b4e0e9ecda1e1a947ddcfb1ca7b2309f317c) preserve the subdivision carrier instead of forgetting contacts. Here retaining the four-point lines detaches the incidence question from the adjacency spectrum.
- [Hamilton atoms in tournament metagraphs](https://github.com/eliottcassidy2000/math/commit/47dd75f996957cb2e584ab2902b52c8faf86e5af) track a count on a quotient without replacing its marked state space. The analogous distinction here is between the equal spectral views of the Gram matrices and the common integral incidence map. This is not an absolute shtuka construction.

## Replay

Append immediately before `const encoded` in the [association-scheme generator](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb), or use just its prefix up to that line. It recovers the lines, checks the rooted Gram spectrum and performs exact elimination over the required small moduli.
```js
const nn=Q.length;
function walks(u){
 let v=new Int32Array(nn);v[u]=1;
 for(let a=0;a<4;a++){
  const w=new Int32Array(nn);
  for(let i=0;i<nn;i++)if(v[i])for(const j of Q[i])w[j]+=v[i];v=w;
 }return v;
}
const A12=Q.map((e,i)=>{const w=walks(i);return e.filter(j=>w[j]===638)});
if(A12.some((n,i)=>n.length!==12||n.some(j=>!A12[j].includes(i))))throw Error("orbital");
const idx=Array.from(walks(0)), sigs=[...new Set(idx)].sort((a,b)=>a-b), rel=idx.map(s=>sigs.indexOf(s));
const mat=sigs.map(()=>null), ss=sigs.map((_,i)=>rel.filter(j=>j===i).length);
for(let i=0;i<nn;i++){
 const c=sigs.map(()=>0);for(const j of A12[i])c[rel[j]]++;
 if(!mat[rel[i]])mat[rel[i]]=c;else if(String(mat[rel[i]])!==String(c))throw Error("not equitable");
}
const L=new Map();
for(let i=0;i<nn;i++)for(const j of A12[i])if(j>i){
  const k=[i,j,...A12[i].filter(x=>A12[j].includes(x))].sort((a,b)=>a-b);
  if(k.length!==4||k.some(y=>k.some(z=>y!==z&&!A12[y].includes(z))))throw Error("not line");
  L.set(k.join(","),k);
}
const lines=[...L.values()];if(lines.length!==nn)throw Error("line count");
const roots=[-4,-3,-2,2,6,7,12], sq=[-3n,-3n,1n];
function times(f,r){const q=Array(f.length+1).fill(0n);f.forEach((x,i)=>{q[i]-=BigInt(r)*x;q[i+1]+=x;});return q;}
const Nn=BigInt(ss.reduce((a,b)=>a+b,0)), root=sigs.indexOf(2802);
const mu=roots.reduce(times,sq.slice());
const v=sigs.map((_,j)=>+(j===root)).map(BigInt), power=[v];
for(let i=1;i<=mu.length;i++)power.push(mat.map(row=>row.reduce((s,x,j)=>s+BigInt(x)*power.at(-1)[j],0n)));
const apply=f=>sigs.map((_,i)=>f.reduce((s,x,j)=>s+x*power[j][i],0n));
if(apply(mu).some(Boolean))throw Error('root minimum check');
const mult=roots.map(r=>{
 const f=roots.filter(t=>t!==r).reduce(times,sq.slice()), y=f.reduceRight((s,x)=>BigInt(r)*s+x,0n), a=Nn*apply(f)[root];
 if(a%y!==0n)throw Error('multiplicity');return Number(a/y);
});
const U=(Number(Nn)-mult.reduce((a,b)=>a+b,0))/2;
function rank2(rows){
 const b=Array.from({length:1750},(_,i)=>1n<<BigInt(i)), P=new Map();let operations=0;
 for(const row of rows){let u=row.reduce((s,j)=>s|b[j],0n);
  while(u){const k=u&-u,v=P.get(k);if(v===undefined){P.set(k,u);break;}u^=v;operations++;}
 }return [P.size,operations];
}
function rank3(rows){
 const b=Array.from({length:1750},(_,i)=>1n<<BigInt(i)), P=new Map();let operations=0;
 for(const row of rows){let a=row.reduce((s,j)=>s|b[j],0n),b2=0n;
  while(a|b2){
   const u=a|b2,k=u&-u,v=P.get(k);
   if(!v){P.set(k,a&k?[a,b2]:[b2,a]);break;}
   const [c,d]=a&k?[v[1],v[0]]:v,w=c|d;
   const x=(~u&c)|(a&~w)|(b2&d), y=(~u&d)|(b2&~w)|(a&c);
   a=x;b2=y;operations++;
  }
 }return [P.size,operations];
}
function rankMod(rows,p){
 const n=rows.length,P=Array(n).fill(null), table=Array.from({length:p},(_,z)=>Array.from({length:p},(_,a)=>Array.from({length:p},(_,b)=>(a+2*p-z*b%p)%p)));
 let r=0;
 const inv=Array.from({length:p},(_,a)=>Array.from({length:p},(_,b)=>b).find(b=>a*b%p===1));
 for(const row of rows){
  const L=new Uint8Array(n);for(const j of row)L[j]=1;
  for(let i=0;i<n;i++)if(L[i]){
   const W=P[i];if(!W){if(L[i]!==1){const s=inv[L[i]];for(let j=i;j<n;j++)L[j]=L[j]*s%p;}P[i]=L;r++;break;}
   const S=table[L[i]];for(let j=i;j<n;j++)if(W[j])L[j]=S[L[j]][W[j]];
  }
 }return r;
}function halfRowsMod4(rows){
 const n=rows.length,B=Array.from({length:n},(_,i)=>1n<<BigInt(i)), P=new Map(), residual=[];
 function insert2(a){
  while(a){const k=a&-a,v=P.get(k);if(v===undefined){P.set(k,a);return;}a^=v;}
 }
 const odd=new Map();
 for(const row of rows){
  let a=row.reduce((s,j)=>s|B[j],0n),b=0n;
  while(a){const k=a&-a,v=odd.get(k);if(!v){odd.set(k,[a,b]);break;}
   const [c,d]=v;b=b^d^(~a&c);a^=c;
  }
  if(!a)residual.push(b);
 }
 for(const [x] of odd.values())insert2(x);
 for(const y of residual)insert2(y);
 let u=(1n<<BigInt(n))-1n;
 while(u&&P.has(u&-u))u^=P.get(u&-u);
 return [odd.size,P.size,u===0n];
}
if(String(mult)!=="357,84,375,168,105,84,1"||U!==288)throw Error("spectrum");
if(rank2(lines)[0]!==1392||rank3(lines)[0]!==1393||
   rankMod(lines,5)!==1393||rankMod(lines,11)!==1393||
   String(halfRowsMod4(lines))!=="1392,1393,true")throw Error("lattice ranks");

```
