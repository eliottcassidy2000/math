# When both Gilbreath wall and contact reads can be wrong

The [reverse observer atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/2ddfd3b816ab06acf54ee9091b8ea65029776654/abstract-concepts/gilbreath-contact-side-information-wall-distance.md) takes contacts as exact side information. Drop that assumption but keep a clean boundary: compare wall words whose difference is finitely supported, and read every site of their wall and contact difference, including the whole width-r halo. This is the unpadded cap-two binary model, not the actual prime array. There is no claim for a truncated halo.

Over F₂ let P be the nonzero polynomial encoding a wall difference. The exact least number of changed bits across both streams is
`d(r)=min_P (wt(P)+wt((1+x)^r P))`.
Shifts/reflection do not affect this weight. Thus t errors and e erasures can be repaired in every bounded guarded window if 2t+e<d(r); a minimizing example realizes ambiguity in a large enough window at equality. This is the usual halfway argument on two possible transcripts, and the model permits all finite wall differences.

## Sharp first thresholds

- d(r)=3 exactly for powers of two.
- d(r)=4 exactly for a contiguous run of at least two 1s in the binary expansion of r.
- d(r)=5 exactly for two nonadjacent 1s.
- Other widths satisfy d(r)≥6. In particular **d(21)=8**, so width 21 can repair three wrong reads anywhere in the two streams, with the stated guard. Width 7 has distance 4.

**Proof.** Output weight is positive and even. If P is a monomial its output has weight 2^popcount(r), by the binomial submask identity. For any output of weight 2, remove its monomial shift and write it as 1+x^m with m=2^a u, u odd. The multiplicity of the root x=1 is exactly 2^a, so necessarily 2^a≥r. Moreover its quotient by (1+x)^r is
```
(1+x)^(2^a-r) * (1+x^(2^a)+...+x^((u-1)*2^a)).
```
The first factor has degree <2^a, so the translated copies are disjoint. The input weight is exactly u·2^popcount(2^a−r). Hence weight 2 is possible precisely when 2^a−r is a single binary place and u=1, i.e. r is a contiguous binary run of length at least two. Input weight 3 with output weight 2 is impossible for non-dyadic r: the displayed input weight is then even. This exhausts all total weights up to five.

## Exact width 21 replay

For width 21 any weight-two output takes input weight ≥8: 32−21=11 has three binary places, and larger candidate powers only append more places to the complement. Thus a pair of total weight ≤8 cannot have output weight 2. With output weight ≥4 its input weight is at most 4. To minimize, translate the support to start at zero and assume consecutive input positions are at distance ≤21: a larger gap splits input and output into disjoint components, and dropping one strictly reduces the cost. Enumerating these gaps gives minimum output weights 8,8,8,4 for input weights 1,2,3,4. The last minimum is attained by P=1+x+x²+x³; its output is (1+x)^24 with four terms. This certifies d(21)=8.

```js
const r=21;
let B=0n;
for(let i=0;i<=r;i++) if((i&r)===i) B|=1n<<BigInt(i);
function wt(n){let t=0;for(;n;n&=n-1n)t++;return t;}
const out=[];
for(let w=1;w<=4;w++){
 let best=Infinity;
 function visit(last,left,Q){
  if(!left){best=Math.min(best,wt(Q));return;}
  for(let j=1;j<=r;j++){
   const t=last+j;visit(t,left-1,Q^(B<<BigInt(t)));
  }
 }
 visit(0,w-1,B);out.push(best);
}
if(out.join()!=="8,8,8,4") throw Error(out);
```

The higher repair capacity arises from the geometry of the binary digits, not from arithmetic of prime gaps. To connect it to the conjecture one would need a prime-specific statement controlling where the actual nonlinear residuals occur or how many enter each guarded region.
