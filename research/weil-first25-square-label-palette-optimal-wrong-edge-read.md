# Wrong edge reads on the size-25 square-label cycle palette

The [square-label palette](https://github.com/eliottcassidy2000/math/blob/1ec19e6d4f947d2d6c94913dbd3f5e551d04bdb8/research/first-25-square-sum-cycle-palette-and-five-edge-repair.md) leaves four binary cycle coordinates hidden at size 25. Keep that palette trustworthy, and ask distinct named edge-presence questions about the unknown binary cycle state. The sharp fixed budgets are **4 clean, 5 for one known erasure, and 8 for one wrong answer**. Seven arbitrary XOR queries can correct an error, but seven individual edges cannot. There are exactly **4,224** optimal eight-edge banks.

This is not the [Hamilton path reading problem](https://github.com/eliottcassidy2000/math/blob/1a76fafe95fa83185b814e261bed6e8a30a2b82a/research/weil-first25-hamilton-paths-optimal-fault-reading-banks.md): one wrong individual edge answer was impossible there even with the whole graph. Here the response differences are the 15 nonzero vectors in the four-dimensional zero-palette kernel. Every palette fiber is a coset of the same kernel, so the same bank and distance work in every fiber.

## The two proofs

For arbitrary XORs, take four clean edge coordinates (four from the known five-edge erasure bank) and add the three binary Hamming checks. Radius-one balls give 16(1+6)>2^6, so seven is sharp in unrestricted XORs. Pure edge reads have only nine distinct nonzero restrictions to the kernel. Two physical edges with the same restriction can both be queried; they are distinct readings, and counting them as one would give the wrong optimum. They have multiplicities 3,6,2,2,5,2,1,1,2. For each profile of how many physical edges are chosen of each type, require at least three nonzero responses on every nonzero kernel vector. This is exactly the one-wrong-bit distance test. The exhaustive small profile certificate below gives no profile of size seven and 18 profiles of size eight. Multiplying the appropriate binomial coefficients counts all 4,224 physical banks. One witness is
```
2–7, 2–14, 2–23, 3–6, 3–22, 4–12, 4–21, 15–21.
```
An actual correction can list the 16 cycle states with the observed palette and choose the single state within distance one.

This uses the [square-sum marked endpoints](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md), [the marked coordinates behind a binary matrix](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), and [pivot charging after restricting to the actual residual subspace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md). No claim about noisy palette bits or adaptive questions is included.

```js
const C=[[21,15,7,0,2],[25,24,8,0,3],[26,24,11,10,13,22,5,6],[27,22,13,10,11,24,8,9],[28,2,0,8,24,11,12],[29,20,17,4,5,22,13,14],[30,19,1,0,7,16],[31,3,0,8,24,11,10,13,23]],P=[11,21,30,30,21,30,17,55];
const H=[];
for(let mask=1;mask<256;mask++){
 let x=0n,p=0;
 C.forEach((c,i)=>{if(mask>>i&1){p^=P[i];for(const j of c)x^=1n<<BigInt(j);}});
 if(!p)H.push(x);
}
if(H.length!==15)throw Error("kernel");
const D=new Map();
for(let j=0;j<32;j++){
 const s=H.map(x=>String(x>>BigInt(j)&1n)).join("");
 if(s.includes("1"))D.set(s,(D.get(s)||0)+1);
}
function count(n){
 const V=[...D];let profiles=0,banks=0;
 function go(i,r,b,w){
  if(i===V.length){if(!r&&b.every(x=>x>=3)){profiles++;banks+=w;}return;}
  const [s,m]=V[i];let c=1;
  for(let k=0;k<=Math.min(r,m);k++){
   if(k)c=c*(m-k+1)/k;
   go(i+1,r-k,b.map((x,j)=>x+k*Number(s[j])),w*c);
  }
 }
 go(0,n,Array(15).fill(0),1);return [profiles,banks];
}
if(count(7).join()!=="0,0"||count(8).join()!=="18,4224")throw Error("bank count");
const B=[4,5,6,7,9,11,12,28];
if(H.some(x=>B.filter(j=>x>>BigInt(j)&1n).length<3))throw Error("witness");
```
