# Reverse receipt coverage through nine odd occurrences

The [anchored wedge receipts](https://github.com/eliottcassidy2000/math/blob/c67b5ade63a6c464c89dc1977d5d3ed6d9cd3d6c/research/collatz-anchored-wedge-arithmetic-cut-certificates.md) attach all odd seeds in classes 2 mod 3 and 4 mod 9 to smaller seeds via incoming shortcut words 1 and 110. The next new class is **10 mod 81**, using word **111010**, with smaller predecessor (64n−73)/81. Two more classes, 433 and 604 mod 729, enter at six odd occurrences. These are reverse receipts: they do not claim that n drops below itself on that word.

For a word with d=3^o, M=2^t, b≥0, its inverse is exact on n≡M⁻¹b mod d and yields x=(Mn−b)/d. If M<d, every sufficiently large n in that class gives 0<x<n. The affine identity and unique dyadic guard ensure it follows the specified word. Conversely M>d cannot give a smaller predecessor for all sufficiently large n in any class. Equality is only the trivial length-zero word. Thus with at most K odd occurrences every reverse cylinder holding for sufficiently large positive seeds is in a finite census: t satisfies 2^t<3^K. This proves exact *asymptotic union density within that particular menu*, not general optimality of reverse-routed or lateral certificates.

The numbers of covered classes modulo 3^K for K=1,...,9 are
```
1, 4, 12, 37, 111, 335, 1013, 3039, 9145.
```
Odd target seeds sample these classes uniformly (the clock is odd), and all even seeds descend. The combined elementary coverage at K=9 is 14414/19683 ≈ 0.732307 (rather than 13/18 ≈ 0.722222 at K=2). Independently of K, no nonempty predecessor word can end at a positive multiple of three on this menu: the last odd step produces a residue nonzero mod 3, and subsequent halving preserves it. Reaching beyond that barrier requires a forward or common-future receipt. This identifies a genuine coverage gap, not just room for more chord bits.

```js
function inverseCensus(K){
 const L=3**K,mask=new Uint8Array(L),newRows=[];
 let M=1;for(let t=1,lim=1;2**t<3**K;t++){
 M=2**t;for(let w=0;w<M;w++){
 let d=1,m=1,b=0,o=0;for(let j=0;j<t;j++){if(w>>j&1){o++;d*=3;b=3*b+m;}m*=2;}
 if(d<=m||o>K)continue;let r=0;while((m*r-b)%d)r++;
 let extra=0;for(let i=r;i<L;i+=d)if(!mask[i]){mask[i]=1;extra++;}
 if(extra)newRows.push([Array.from({length:t},(_,j)=>w>>j&1).join(""),d,m,b,r,extra]);
 }}
 return {L,c:mask.reduce((a,b)=>a+b,0),newRows};
}
const want=[1,4,12,37,111,335,1013,3039,9145];
for(let k=1;k<=9;k++){const r=inverseCensus(k);if(r.c!==want[k-1])throw Error(JSON.stringify(r));}
```

In the replay every integer stays safely small at K≤9. This is not a proof of arbitrarily large K coverage or of Collatz.
