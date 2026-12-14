# Exact least fold support at every depth

The [three-label classification](https://github.com/eliottcassidy2000/math/blob/ca8c9bf0807493562979d71522b674a949ff7fa0/research/ramanujan_gilbreath_dyadic_three_label_fold_marks.md) isolates powers of two. The same parity separation gives an exact extremum at *all* depths, and identifies a concrete integer lift of the Rule 90 support.

**Theorem.** For a strict depth-d absolute-difference gate on unrestricted inputs, the minimum number of nonzero gradient entries is 2^popcount(d). It is attained with coefficient polynomial
`P_d(X) = product over set bits j of d of (X^(2^j)−1)`.
For strictly increasing inputs, the same minimum and the same polynomial are attainable whenever d is not a power of two greater than 1. At d=2^k≥2 the minimum is 3 and the polynomial can be `(X^(d/2)−1)^2`. All constructions can use integer inputs, and the unrestricted one can already be chosen positive.

**Lower bounds.** Modulo 2 the gate's affine coefficients equal the row (1+X)^d regardless of signs, so the odd support has 2^popcount(d) entries. If labels are increasing then for d≥2 the affine coefficients also annihilate constants and linear trends. The extreme coefficients are ±1, hence support two is impossible, and support three at a dyadic depth must be the equally spaced second difference, up to overall sign.

**The unrestricted signed lift.** For a low word L and a high word H with positive entries and no ties in their own cones, scale H until every entry in every level of its cone exceeds max(L). Every noninitial value of L is bounded by max(L). Interleave L,H so low sites have even indices. Two fold steps decimate onto the separate parity words, because the middle label of each adjacent triple is a strict extremum and cancels. Repeat this argument at successive pairs of steps. At d=2m, choose the low word to realize P_m and the high word to realize P_(m−1), with lengths m+1 and m. After m paired steps only the low top remains, giving P_m(X²). At d=2m+1 use two copies of the word realizing P_m, scaling the high copy as above. After m paired steps the high top exceeds the low one, and its gradient minus the low gradient is (X−1)P_m(X²). Start at a positive one-letter word at d=0. This proves the product recursion, with strict comparisons throughout. Scaling changes labels, not coefficients.

**The increasing input lift.** For odd d, first choose the positive gap word just constructed at unrestricted depth d−1. Only even gap indices support its polynomial P_(d−1); integrate the gaps to produce increasing labels. The ordinary first difference multiplies the gap-read polynomial by X−1, giving P_d. To double a depth m≥2, start from a positive gap word A at that depth. Use low word C−A for C>max(A), and high word A scaled as above. At the top, the low gradient is minus the original gap gradient, so the final subtraction interleaves two *equal* copies of the original gradient. If the old gap polynomial was Q then the new one is (1+X)Q(X²), and the label polynomial changes from (X−1)Q(X) to (X²−1)Q(X²), exactly substitution X→X². At depth 2 start with strictly increasing positive gaps (1,2), giving (X−1)^2 on labels. Doubling shifts the polynomial and proves all even depths.

This is a workbench for exact affine charts, not a claim that real prime windows attain the minimum at all depths. The sign choices on the strict constructed chambers are *realized* by the same tape, rather than assigned as free data. The factorization shows when the Rule 90 support can survive in characteristic zero without any extra coordinate, and when the increasing first step forces the repeated midpoint factor.

Replay constructs and checks all coefficients, with no ties, at all depths through 96 in both models.

```js

const mx=a=>a.reduce((x,y)=>x>y?x:y);
function weave(L,H){
 H=H.map(v=>v*(mx(L)+1n));let z=[];
 for(let i=0;i<L.length;i++){z.push(L[i]);if(i<H.length)z.push(H[i]);}
 return z;
}
function free(k){
 if(!k)return [1n];
 const m=k>>1,A=free(m);
 return weave(A,k&1?A:free(m-1));
}
function gaps(d){
 if(d&1)return free(d-1);
 if(d===2)return [1n,2n];
 const A=gaps(d/2);return weave(A.map(v=>mx(A)+1n-v),A);
}
function coeff(v){
 v=v.slice();const n=v.length,g=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 for(let t=1;t<n;t++)for(let i=0;i<n-t;i++){
  const h=v[i+1]-v[i];if(!h)throw Error("tie");let s=h>0n?1:-1;
  v[i]=s>0?h:-h;g[i]=g[i].map((a,j)=>s*(g[i+1][j]-a));
 }
 return g[0];
}
function lucas(d){let s=Array(d+1).fill(0);s[0]=1;for(let b=1;b<=d;b*=2)if(b&d){let t=s.slice();for(let i=0;i<=d;i++)s[i]=(i>=b?t[i-b]:0)-t[i];}return s;}
for(let d=1;d<=96;d++){
 let A=coeff(free(d));if(String(A)!==String(lucas(d)))throw Error("unrestricted "+d);
 let v=[0n];for(let x of gaps(d))v.push(v.at(-1)+x);
 let B=coeff(v),T=lucas(d);
 if(d>=2&&!(d&(d-1))){T=Array(d+1).fill(0);T[0]=T[d]=1;T[d/2]=-2;}
 if(String(B)!==String(T))throw Error("increasing "+d);
}
console.log("96 strict constructions in each model, all coefficients matched");

```
