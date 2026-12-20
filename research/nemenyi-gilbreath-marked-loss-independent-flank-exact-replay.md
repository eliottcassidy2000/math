# Exact Gilbreath endpoint balances by separating the two flanks

For a depth-`n` absolute-difference triangle on an integer base in `[0,M]`, write `D=M-apex` and score the base by the smaller of its two endpoint distances to `{0,M}`. For every sufficiently large `M` the exact scores are:

| Depth | 12 | 13 | 14 | 15 | 16 | 17 | 18 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Deficit 1 | 5 | 8 | 12 | 20 | 35 | 46 | 40 |
| Deficit 2 | 15 | 21 | 36 | 70 | — | — | — |

A dash means not computed. The unit values through depth 13 reproduce [the full-row replay](https://github.com/eliottcassidy2000/math/blob/cdff463c0251917fc5a90e0948fee3a308fe04f3/research/cauchy-gilbreath-unit-deficit-exact-balanced-endpoints.md). Depth 18 is strictly below depth 17; a larger triangle does not automatically preserve a balanced endpoint witness.

## Separator theorem

At a marked child of value `w` the reverse parents, in the specified order, are `w+l,l` for a nonnegative loss `l`. Continue the mark through the larger parent, breaking a tie arbitrarily. A turn word plus the tape of the `n` sibling losses and the final marked deficit determines these pairs at every row. The tape is nonnegative and sums to `D`.

After fixing that tape and those turns, the set of possible cones is a **Cartesian product of the left and right flank histories**. Indeed, on either flank its old entries are read nearest first. Starting at the marked parent on a staying flank, or at the new sibling on a growing flank, reconstruct each outward entry from the previous entry `a` and the known old flank entry `b`: choose either `a+b` or `a-b` in `[0,M]`. The central pair is already fixed. No old entry of the other flank is ever read. This proves the factorization by induction, including an empty flank whose endpoint is the mark. Both individual maxima can be attained in the *same* cone. Thus enumerate two lists rather than their Cartesian product; take the minimum of the two maxima before optimizing over turns and tapes. The factorization also holds for real tapes. It is a marked version of the [staircase address versus survival distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): the boundary geometry alone does not separate the two histories until the shared loss tape is fixed.

## Stable cap and a non-vertex optimum

Put `B_k=binom(k-1,floor((k-1)/2))` for `k>=1`. It suffices for `n>=3` that `M>D*(B_n+2*B_(n-1))`. The [named-site bound](https://github.com/eliottcassidy2000/math/blob/d47417a262c1273e2b22f989b4f9aba7c11bb915/research/gilbreath-real-cap-sharp-position-by-position-stability.md) bounds each deviation at row `k` by `D B_k`, and at each interior site by `D B_(k-1)`. Thus the total deviations in a comparison at row `k>=3` are at most `D(B_k+2 B_(k-1))`; the first two rows are covered directly by `3D`. This threshold exceeds twice every site bound. Decompose each entry uniquely as `bM+e` with bit `b` and signed error `e`. Equal parent bits give low child with deviation `|e-e'|`; opposite bits give high child with deviation `|e|+|e'|` (a low child would require the three deviations to sum to `M`). Changing `M` above threshold preserves every bit, signed error, score, and tape. The same transfer holds for real caps and deficits.

At a vertex of the real normalized loss simplex (one nonzero loss), change to an integer reference cap after normalizing the deficit to 1. Every inverse entry is then integer, so the unit row of the table is the exact maximum over *all* vertices, including for real caps above threshold. The deficit-two depth-15 case attains normalized score **35**, whereas every vertex is at most **20**. Its marked losses are one unit each at steps 4 and 11. A witness at sufficiently large cap is:
```
M−70,M−35,M−15,M−5,M−1,M,M,M,M,0,0,0,1,5,23,87
```
This is an actual cone, not a mixture of independent endpoint certificates.

Positive-base variant: for an integer base in `[1,M]` with apex `M-2`, subtract 1 from every base site. This reduces the cap and deficit by one without changing any difference row. An endpoint score changes upward by at most one when reversing the translation. At depths 14, 15, and 16 the exact positive-base scores are respectively **13, 21, 36**, attained by translated unit witnesses. Positivity is necessary for a prime half-gap tape but does not enforce consecutive-prime arithmetic. These finite-depth results do not prove Gilbreath or assert sharpness for unrestricted real loss mixtures.

## Exact replay (JavaScript)

```js
function split(n,M,D){
 const A=Array.from({length:n+1},()=>new Int32Array(n));
 let w,side,top,ar;
 const loss=new Int32Array(n+1), rem=new Int32Array(n+1);
 function row(k,len){
   if(k===n){const x=len?A[k][len-1]:M-loss[n];const q=Math.min(x,M-x);if(q>top){top=q;ar=Array.from(A[k].slice(0,len));}return;}
   const turn=(w>>k)&1;
   const grows=turn!==side;
   const lo=loss[k], hi=M-rem[k], a=grows?lo:hi;
   if(grows)A[k+1][0]=lo;
   fill(k,len,+grows,0,a);
 }
 function fill(k,len,j,i,a){
   if(i===len){row(k+1,j);return;}
   const b=A[k][i];
   if(a+b<=M){A[k+1][j]=a+b;fill(k,len,j+1,i+1,a+b);}
   if(b&&a>=b){A[k+1][j]=a-b;fill(k,len,j+1,i+1,a-b);}
 }
 let best=-1,wit=[],receipt=[];
 for(w=0;w<1<<n;w+=2){
  const left=w.toString(2).replace(/0/g,"").length;
  const right=n-left;
  tapes(0,D);
 function tapes(k,d){ if(k<n){for(let z=0;z<=d;z++){loss[k]=z;rem[k]=d-z;tapes(k+1,d-z);}return;}loss[n]=d;
   side=left<=right?0:1;const first=side;top=-1;row(0,0);
   if(top<=best)return;
   const other=ar,t=top;side^=1;top=-1;row(0,0);
   if(Math.min(t,top)<=best)return;
   best=Math.min(t,top);
   const L=first===0?other:ar,R=first===0?ar:other;
   wit=L.slice().reverse().concat(M-loss[n],R);receipt=[w,Array.from(loss)];
  }
 }
 let x=wit;while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
 if(x[0]!==M-D)throw Error("witness fails");
 return {n,best,wit,receipt};
}
const expected = [
  [12,1,5],[13,1,8],[14,1,12],[15,1,20],[16,1,35],[17,1,46],[18,1,40],
  [12,2,15],[13,2,21],[14,2,36],[15,2,70]
];
const B = k => { let a=1; for (let j=1;j<=((k-1)>>1);j++) a=a*(k-j)/j;return a; };
for (const [n,d,b] of expected) {
  const M=1+d*(B(n)+2*B(n-1));
  const o=split(n,M,d);
  if(o.best!==b) throw Error(JSON.stringify(o));
}
```

To replay the positive-base variant, increase the cap by 1, add 1 to each witness coordinate, and measure its distances to the new caps `0,M+1`. The translate of the first-returned unit witness works at depths 14 and 16. At depth 15 a positive-base witness has entries `36,21,11,5,2,1,1,1,M,1,1,1,2,5,11,21` at original cap `M`.
