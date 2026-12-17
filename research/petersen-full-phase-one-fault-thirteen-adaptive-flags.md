# Thirteen adaptive flags repair the full Petersen phase with one fault

The [13-read Petersen audit](https://github.com/eliottcassidy2000/math/blob/95f7f7f815b445ac4bbd33c066287682053b2382/research/hardy-petersen-binary-one-lie-thirteen-optimal.md) was binary. The **same optimum holds for the full fractional phase** when trusted pentagon measurements specify integrality only and one additional physical flag reading modulo 1 may be wrong. The protocol never rereads a flag. Its first nine reads are fixed and recover the continuous color part robustly; four adaptive reads then suffice for the remaining binary cut. The construction also works over cyclic coefficient groups, with sharpness whenever there is nonzero 2-torsion.

## Peel off the doubles before taking any binary decisions

In the [integral perimeter lattice](https://github.com/eliottcassidy2000/math/blob/ed8b33591407fb429bf2c09a7accaa7a80a1ebe0/research/heawood-petersen-integral-perimeter-lattices.md), the saturated row lattice S has equal totals on the five color classes, and its quotient by the pentagon rows has exponent two. Thus if x is an invisible phase then 2x annihilates S: **2x_e=g_i** is constant on color i, with Σ_i g_i=0. A color is the symbol missing from the two disjoint endpoint pairs.

Order the vertices by lexicographic pair of symbols 0,…,4 and the flags lexicographically by vertex indices. Read flag indices 0,1,2,3,4,5,7,8,12 (zero-based). The color multiplicities are 1,2,2,2,2 in some order. In the doubled record any two possible five-tuples g differ in at least two colors (their sum is prescribed), so their nine-read records have distance at least three. Hence the correct g is identified even if the bad flag changes its doubled value. Choose one half h_i of each g_i; such halves exist because each actual color occurs. Their sum is killed by 2 and can be made zero by adjusting one half by that sum. Subtract h_i from each color. The remainder lies in the 2-torsion subgroup and satisfies the pentagon equations there, so is a cut. In Q/Z there is then at most one wrong **binary** reading among all probes; an invalid value can be recorded arbitrarily as a bit.

## Four-read certificate after the fixed nine-read prefix

Let C be the 512 binary cuts, represented as 15-bit masks. The nine-read bank is B=4543. The set of restrictions C|B has 256 values. There are just two nine-bit transcript cosets, represented by y=0 and y=2. Translation by any known cut with the correct prefix takes a transcript to one of those representatives and is subtracted from later replies. The remaining candidate list U needs no error so far, W needs one. Within a query branch with reply z on edge e, the lists become
     
    U' = {c∈U : c_e=z},
    W' = {c∈W : c_e=z} ∪ {c∈U : c_e≠z}.

The following exact replay constructs the remaining decision trees for both cosets, with no repeats. Empty branches are impossible under the model. The first line defining vertices fixes the edge order completely.

```js
const V=[];
for(let i=0;i<5;i++) for(let j=i+1;j<5;j++) V.push((1<<i)|(1<<j));
const E=[];
for(let i=0;i<10;i++) for(let j=i+1;j<10;j++) if(!(V[i]&V[j])) E.push([i,j]);
const C=Array.from({length:512},(_,s)=>E.reduce((m,[i,j],e)=>
  m|((((s>>i)^(s>>j))&1)<<e),0));
const B=4543;
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const proj=new Set(C.map(c=>c&B));
if(proj.size!==256||proj.has(2))throw Error("prefix cosets");
function solve(U,W,A,d){
  if(U.length+W.length<=1)return U[0]??W[0]??-1;
  if(!d||U.length*(d+1)+W.length>2**d)return null;
  for(let e=0;e<15;e++)if(A>>e&1){
    const a=[];
    for(let z=0;z<2;z++){
      const p=c=>(c>>e&1)===z;
      const x=solve(U.filter(p),[...W.filter(p),...U.filter(c=>!p(c))],A^(1<<e),d-1);
      if(x===null)break;
      a.push(x);
    }
    if(a.length===2)return [e,...a];
  }
  return null;
}
for(const y of [0,2]){
  const U=C.filter(c=>(c&B)===y), W=C.filter(c=>pop((c&B)^y)===1);
  if(solve(U,W,32767^B,4)===null)throw Error("missing decision tree");
  console.log(y,U.length,W.length); // 0,2,6 and 2,0,12
}
```

The binary lower bound applies to the full model by restricting the unknown to half-cuts and the error to a binary flip: 512·13>2^12. Hence 13 is sharp for fractional phases, not just the binary quotient. The result repairs finite data under an error and does not address the twin-prime cancellation.
