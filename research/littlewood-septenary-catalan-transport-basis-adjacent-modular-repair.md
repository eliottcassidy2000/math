# The 429 transport coordinates have a Catalan basis

The rational rank 429 in the [septenary triple-transport problem](https://github.com/eliottcassidy2000/math/blob/1e085db2c3d978365d982cc9c6acec63986a56ea/research/septenary39-triple-transport-saturation-index-three.md) is not just numerology: **the 429 permutations avoiding the pattern 321 are an integral basis of the column lattice**, not necessarily a basis of its saturation. In any degree n, these Catalan-many rows give a basis for middle-weight transport.

## Integral straightening

Let P_k(π) be the permutation matrix for the action of π on k-subsets. Choose three positions occupied by a decreasing triple. In the alternating sum over the six orders of those three values, the action on each subset cancels: among the three positions two have the same membership status, so interchanging them pairs opposite signs with the same image. The decreasing order is lexicographically largest. Its transport column is thus an integer combination of strictly earlier ones. Iterating expresses every column using only 321-avoiders. This works simultaneously at all subset sizes, over every ring.

For the middle weight k=floor(n/2), the characteristic-zero permutation module splits into the inequivalent two-row constituents with shapes (n−j,j), j=0,…,k, once each (Young's rule). The matrix coefficient space therefore has dimension Σ_j f^(n−j,j)² = C_n: under Robinson–Schensted these pairs of tableaux are precisely the 321-avoiding permutations. See [Billey, Jockusch and Stanley on 321-avoiders](https://sites.math.washington.edu/~billey/papers/bjs.pdf). Hence the spanning family is independent and is an integral basis of the image lattice. The argument does not identify the saturation. It replaces n! columns by C_n columns even if that reduced matrix loses rank after reduction.

## Two adjacent weights repair the observed modular losses

Exact ranks for the basis at the middle weight, over F₂ and F₃:

| Points | Rational | F₂ middle | F₃ middle |
|---:|---:|---:|---:|
| 1–3 | 1, 2, 5 | 1, 2, 5 | 1, 2, 5 |
| 4 | 14 | 13 | 14 |
| 5 | 42 | 42 | 42 |
| 6 | 132 | 116 | 131 |
| 7 | 429 | 429 | 428 |
| 8 | 1430 | 1233 | 1381 |
| 9 | 4862 | 4861 | 4813 |

Stacking the middle and next lower weight gives **full Catalan rank at both primes in every degree tested through nine**. For seven points the one ternary direction invisible on triples is detected by the pair read. For nine points, being odd no longer rules out a binary defect. These are exact finite rank comparisons; the two-weight sufficiency assertion is not claimed beyond nine.

There is a natural recursion for the experimental repair. Add one fixed point to a permutation at even n=2m. The middle chart on n+1 points restricts to the two charts at weights m and m−1 on the old points, according as the fixed point is omitted or included. At odd n=2m+1 the two charts after adding a point are instead weights m+1 and m, which are equivalent by complementation. Thus the even-to-odd extension can recover hidden old directions, while the odd-to-even extension cannot on the old permutations. Neither extension by itself proves the positive integer width-39 classification.

## Replay

This generates 321-avoiders without scanning n! choices. All elimination is exact; the ternary matrices are stored in two bitplanes.

```js
function middle(n,K){
 const M=1<<n, SS=K.map(()=>[]);
 function pc(x){let n=0;while(x){n++;x&=x-1;}return n;}
 for(let x=0;x<M;x++)for(let i=0;i<K.length;i++)if(pc(x)===K[i])SS[i].push(x);
 const ix=SS.map(S=>new Map(S.map((x,i)=>[x,i]))),N=SS.reduce((z,S)=>z+S.length**2,0);
 const P=[], A=[];
 function go(l,m){
 if(l.length===n){P.push(l);return;}
 for(let x=0;x<n;x++)if(!(m>>x&1)){
 let bad=false;for(let i=0;i<l.length;i++)for(let j=i+1;j<l.length;j++)if(l[i]>l[j]&&l[j]>x)bad=true;
 if(!bad)go([...l,x],m|1<<x);
 }}
 go([],0);
 const bits=Array.from({length:N},(_,i)=>1n<<BigInt(i)),F=(1n<<BigInt(N))-1n,G=(1n<<BigInt(P.length))-1n;
 const cols=P.map(p=>{let off=0,z=0n;for(const [k,S] of SS.entries()){ for(const [i,x] of S.entries())z|=bits[off+i*S.length+ix[k].get(p.reduce((r,y,j)=>r|((x>>j&1)<<y),0))];off+=S.length**2;}return z;});
 const R2=[],R3=[];let rank2=0,rank3=0;
 const sub=(a,c,u,v,F)=>{
   const ab=F^(a|c), uv=F^(u|v);
   return [(a&uv)|(c&v)|(ab&u),(c&uv)|(a&u)|(ab&v)];
 };
 for(const [j,q] of cols.entries()){
  let z=q;while(z){const i=z.toString(2).length-1;if(R2[i])z^=R2[i];else{R2[i]=z;rank2++;break;}}
  let a=q,c=0n;
  while(a|c){
   const i=(a|c).toString(2).length-1;
   const s=Boolean(a&bits[i]);
   if(!R3[i]){R3[i]=s?[a,c]:[c,a];rank3++;break;}
   const [u,v]=R3[i];[a,c]=s?sub(a,c,v,u,F):sub(a,c,u,v,F);

  }

 }
 return {n,dim:P.length,rank2,rank3, dep:U.map(([x,y])=>P.flatMap((p,j)=>((x|y)>>BigInt(j)&1n)?[[p.map(a=>a+1).join(""),x>>BigInt(j)&1n?1:-1]]:[])),P,cols};
}
const want=[
 [1,1,1],[2,2,2],[5,5,5],[14,13,14],[42,42,42],
 [132,116,131],[429,429,428],[1430,1233,1381],[4862,4861,4813]
];
for(let n=1;n<=9;n++){
 const k=n>>1;
 if(middle(n,[k]).join()!==want[n-1].join())throw Error("mid "+n);
 if(n>=4&&middle(n,[k,k-1]).some(r=>r!==want[n-1][0]))throw Error("adjacent "+n);
}
```
