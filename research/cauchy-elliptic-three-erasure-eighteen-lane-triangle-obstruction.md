# Eighteen elliptic trace lanes cannot survive three erasures

For all nine rational CM characters the unrestricted three-erasure optimum is **at least 19**. Together with [Euler's 25-lane construction](https://github.com/eliottcassidy2000/math/blob/53a29aa43054a9b918a53cf03a2319315203f3fc/research/euler-elliptic-nine-cm-three-erasure-cut-bank.md), this gives 19–25. The obstruction uses the [trace-span criterion](https://github.com/eliottcassidy2000/math/blob/38b0e6fb901e812284cfa5e653cffbfa32451989/research/riemann-elliptic-multiquadratic-lanes-and-unique-mod24-triple.md); it is not a finite rank test for an elliptic curve.

## Rigidity at eighteen lanes

Let H be a nine-row parity check for the length-18 rank-nine row code. For a named CM row let S be its support of size w. The un-erased zero-lane projection has rank eight, so the only nonzero relation supported on S is the row itself. Thus H_S has rank w−1 and is a circuit. Its complement has at least 11 columns because it must still have rank eight after three erasures. In the quotient by span(H_S), the complement's check columns must be nonzero, distinct, and have no three distinct columns summing to zero. These are the three-column surjectivity conditions for the shortened relation space. A sum-free set in F₂^d has size at most 2^(d−1): translate it by any member to obtain a disjoint set of the same size. Since the quotient has dimension 10−w, this rules out w≥6. The ambient three-erasure test itself forbids circuits of size ≤3. Hence every named row has weight four or five.

If a weight-four row meets any other named row, the other row's circuit has at most three points outside the first support (at least one, since a circuit cannot properly contain a circuit). Their images sum to zero, forbidden. Thus the first row is disjoint from all eight others. Deleting its four coordinates leaves a length-14 rank-eight code with the same three-erasure property for the other eight rows: this follows either from the direct-sum decomposition or by projecting the rank tests. That code is impossible. Each remaining named support has size at least four and complement size at least 10. Its check quotient has dimension at most 6−(4−1)=3, with capacity at most four sum-free points.

So all nine named rows have weight five, and any two intersect in at most one point (two shared points would again leave at most three outside). Let d_j be the number of named rows containing lane j. Then their sum is 45 and their pair count satisfies sum_j binom(d_j,2)≤36. The minimum at sum 45 over 18 entries is exactly 36, attained only at nine twos and nine threes. Consequently **each pair of named rows intersects once**, every lane belongs to either two or three rows, and there are nine lanes of each type.

The weight-two lanes form a simple 2-regular graph on the nine row labels: at each label the five incident lanes account for eight other labels, so exactly two are edges and three are triangles. The weight-three lanes decompose the complement of this graph into triangles. Up to relabeling of the named coordinates for the purpose of checking existence, the possible cycle partitions are **9, 3+6, 4+5, 3+3+3**. Fix one representative leave of each type and enumerate triangle decompositions of its complement. Counts are **2, 6, 0, 12**, respectively. Both decompositions for the nine-cycle violate a named stabilizer distance; the other eighteen fail the ambient distance.

## Standalone exact replay

```js
const edges=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)edges.push([i,j]);
const bit=(i,j)=>1n<<BigInt(edges.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j)));
const all=(1n<<36n)-1n, tris=[];
for(let a=0;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++)
 tris.push([bit(a,b)|bit(a,c)|bit(b,c),(1<<a)|(1<<b)|(1<<c)]);
const incident=edges.map((_,j)=>tris.filter(([e])=>e>>BigInt(j)&1n));
const parity=new Uint8Array(512);for(let x=1;x<512;x++)parity[x]=parity[x>>1]^(x&1);
function quality(B){
 for(let u=1;u<512;u++)if(B.reduce((n,x)=>n+parity[x&u],0)<4)return 0;
 for(let i=0;i<9;i++){
  const outside=B.filter(x=>!(x>>i&1));
  for(let u=1;u<512;u++)if(u!==1<<i && outside.reduce((n,x)=>n+parity[x&u],0)<4)return 1;
 }
 return 2;
}
const out=[];
for(const parts of [[9],[3,6],[4,5],[3,3,3]]){
 let omit=0n,start=0;const pairs=[];
 for(const s of parts){
  for(let j=0;j<s;j++){const a=start+j,b=start+(j+1)%s;omit|=bit(a,b);pairs.push((1<<a)|(1<<b));}
  start+=s;
 }
 const count=[0,0,0];
 function visit(open,L){
  if(!open){count[quality(pairs.concat(L))]++;return;}
  let best;
  for(let j=0;j<36;j++)if(open>>BigInt(j)&1n){
   const choices=incident[j].filter(([e])=>(e&open)===e);
   if(!choices.length)return;if(!best||choices.length<best.length)best=choices;
  }
  for(const [e,x]of best)visit(open^e,L.concat(x));
 }
 visit(all^omit,[]);out.push(count);
}
if(JSON.stringify(out)!==JSON.stringify([[0,2,0],[6,0,0],[0,0,0],[12,0,0]]))throw Error("census");
console.log(out);
```

## Archive crosswalk

- [March order-nine Steiner tournament](https://github.com/eliottcassidy2000/math/commit/22b937bb4f0492e66021b4c1ae7b35362ecf780d): triangle incidence is an exact common representation, but Hamilton-path counts are not the trace test.
- [March n=6 skip-triple tiling census](https://github.com/eliottcassidy2000/math/commit/849cff3df53ee1ebdc1bb61dfbe145323a0836a4): the named missing pieces must be kept through the exhaustive case split. Here that mark is the leave cycle partition.
- [March scalar-transfer regularity experiment](https://github.com/eliottcassidy2000/math/commit/dfe44f55b0ac2910acd246328c33976238d24ce5): equality can force regularity but it need not determine the whole structure. Here 2-regularity still leaves four decompositions into cycle lengths.

## Two Golay-core extension families cannot close the remaining 19-lane case

The upper bound is now [20 by an affine repair](https://github.com/eliottcassidy2000/abstract-structures/blob/fae207d670f78dd6993b9f5e8da44f7272f482ef/abstract-concepts/elliptic-three-erasure-twenty-lane-affine-repair.md) and independently [20 by shortening and puncturing Golay](https://github.com/eliottcassidy2000/math/blob/08466a9782c504cd090484ca8f5175e06179e9f0/research/gauss-elliptic-three-erasures-nineteen-twenty-bracket.md). It is natural to try length 19 Golay-derived cores. The following exhaustive check excludes **both specified rank-eight cores with any ninth row**, not all 19-lane banks.

- Shorten the extended Golay code in coordinates 0,1,2; puncture 3,4; take the even subcode. Exactly 1,168 extension cosets pass the ambient distance test; the largest rank of eligible named rows is 8.
- Shorten it in coordinates 0,1,2,3 and puncture 4. Exactly 888 extension cosets pass the ambient distance test; the largest rank of eligible named rows is also 8.

We use the explicit cyclic generator below, with an overall parity bit added in coordinate 23. No classification of Golay coordinate orbits is used. For a putative length-19 solution, the same quotient-cap argument as above bounds each named row's weight by six: weight at least seven leaves quotient dimension at most four and at least eleven outside check columns, more than a sum-free set there. Thus only rows with weight 4–6 need testing. For each row r, test the weight of the restriction outside r for all words other than 0,r.

```js
const q=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
const w=new Uint8Array(1<<19);for(let x=1;x<w.length;x++)w[x]=w[x>>1]+(x&1);
const weight=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
const rank=L=>{const B=[];for(let x of L){for(const y of B)x=Math.min(x,x^y);if(x)B.push(x);}return B.length;};
const words=[];for(let a=0;a<4096;a++){
 let x=0;for(let i=0;i<12;i++)if(a>>i&1)x^=q<<i;
 x|=(weight(x)&1)<<23;words.push(x);
}
const families=[words.filter(x=>!(x&7)).map(x=>x>>5).filter(x=>!(w[x]&1)),
                words.filter(x=>!(x&15)).map(x=>x>>5)];
const out=[];
for(const D of families){
 if(D.length!==256||rank(D)!==8)throw Error("core");
 const ev=D.filter(r=>r&&w[r]>=4&&w[r]<=6&&D.every(x=>!x||x===r||w[x&~r]>=4));
 const seen=new Set;let tests=0,max=0;
 for(let v=1;v<w.length;v++){
  if(seen.has(v))continue;const E=D.map(x=>x^v);for(const x of E)seen.add(x);
  if(E.some(x=>w[x]<4))continue;
  tests++;
  const eligible=ev.filter(r=>E.every(x=>w[x&~r]>=4));
  for(const r of E)if(w[r]>=4&&w[r]<=6&&D.every(x=>!x||w[x&~r]>=4)&&E.every(x=>x===r||w[x&~r]>=4))eligible.push(r);
  max=Math.max(max,rank(eligible));
 }
 if(seen.size!==1<<19)throw Error("cosets");
 out.push([tests,max]);
}
if(JSON.stringify(out)!==JSON.stringify([[1168,8],[888,8]]))throw Error("extension census");
console.log(out);
```
