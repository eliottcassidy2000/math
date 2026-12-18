# An intermediate base value blocks maximal Gilbreath height

For a finite real tape x of width M≥2 with minimum a and maximum a+D, D>0, take adjacent absolute differences down to the apex. Then

**The apex equals D if and only if the base uses only its two extrema and the XOR of its high-value marks over submasks of M−1 is one.**

In particular even one strictly intermediate base value forces the apex below D. This is a cellwise statement: apply it to the entire base interval beneath any chosen cell, with that interval's own range.

## Proof

All rows after the base lie in [0,D]. A row in [0,D] that contains an interior entry either leaves an interior entry in the next row or becomes an all-zero row. Indeed, if every next entry is 0 or D, any edge touching a strictly interior entry must have difference zero; an interior entry cannot be at distance D from anything in [0,D]. Hence both available neighbors equal it, and this equality propagates across the connected row. The same argument applies to the first differences after translating the base into [0,D]. Thus an interior entry either persists all the way to the apex or the tape becomes zero permanently. If there is no interior entry, write the marks for a+D as binary bits. The first row and all later rows are D times Pascal XOR. In F₂, the support of (1+X)^(M−1) is exactly the binary submasks of M−1 by factoring it into (1+X^(2^j)) over its set bits.

## Three equally spaced levels: no forbidden-adjacency hypothesis

Let the tape lie in {a−h,a,a+h}, h>0, and let e_i mark a noncentral entry. **If any central entry is present, the apex is h times the XOR of e_i over i submask of M−1**, even when neighboring opposite extremes occur. Indeed the whole triangle after the first row is in {0,h,2h}, and the range-attainment lemma excludes 2h at its apex whenever the range actually is 2h. The parity of each scaled difference still obeys XOR, regardless of a local height 2. If there is no center, use the high-extreme marks instead and the apex is 0 or 2h.

Consequently the [three-level adjacent-swap law](https://github.com/eliottcassidy2000/abstract-structures/blob/cb51ca44ee5a0919a7ea65bbc34bcb44aaae5ce2/abstract-concepts/gilbreath-three-level-swap-exact-pascal-support.md) holds without forbidding any adjacent extremes: swapping a central and noncentral entry changes the output by h exactly when its 1-based cut is a proper nonzero submask of M. The adjacent binomial weights add to binom(M,j) modulo two. Swapping extremes while keeping a central entry never changes the apex. This does not say the lower rows agree.

## Actual consecutive prime witnesses

Starting at 233 and 569, respectively, the next five half-gaps are

    (3,1,5,3,3)   and   (1,3,5,3,3).

These are the consecutive prime sequences (233,239,241,251,257,263) and (569,571,577,587,593,599). They differ by precisely the first swap, preserve their multiset and original mod-2 tape, and have apices 0 and 2. The first tape has opposite extremes adjacent, so the earlier no-opposite-extremes version cannot cover it. The two first rows are (2,4,2,0) and (2,2,2,0).

A sieve through 2,000,000 verified the formula on exactly three-level equally spaced windows, as follows. The last column counts adjacent-opposite-extreme windows with apex h rather than zero.

| Width | All three values present | Adjacent opposite extremes | Of those, apex h |
|---:|---:|---:|---:|
| 4 | 8845 | 6482 | 5440 |
| 5 | 3188 | 2485 | 1136 |
| 8 | 106 | 86 | 45 |
| 9 | 48 | 42 | 16 |
| 15 | 8 | 8 | 5 |
| 16 | 7 | 7 | 6 |
| 17 | 6 | 6 | 2 |

The [Pell retreat-front patch](https://github.com/eliottcassidy2000/abstract-structures/blob/c3b301dee872e8caadca840b607b26629015e4ed/abstract-concepts/pell-octant-retreat-front-rule90-collatz-clock.md) is an independent exact binary carrier, where the whole array is XOR. The [depth-118 integer alias](https://github.com/eliottcassidy2000/abstract-structures/blob/cc6f2e6e381268feefb7aaab8b2fd1537739eb77/abstract-concepts/gilbreath-depth118-sharp-short-append-reduction-and-parity-alias.md) is a warning that identical low bits do not generally recover heights; here the missing high bit is ruled out only at cells whose base has an intermediate level. The lemma supplies no uniform prime gap or run bound, and the sample windows are not the leading prime-2 wall.

### Integer replay

```js
const report=console.log;
const X=2000000, c=new Uint8Array(X+1),p=[];
for(let n=3;n<=X;n+=2) if(!c[n]){
  p.push(n);if(n*n<=X)for(let j=n*n;j<=X;j+=2*n)c[j]=1;
}
const g=p.slice(1).map((v,i)=>(v-p[i])/2);
function apex(x){
  for(let j=x.length-1;j>0;j--) for(let k=0;k<j;k++) x[k]=Math.abs(x[k]-x[k+1]);
  return x[0];
}
const stats=[];
for(const M of [4,5,8,9,15,16,17]){
 let tapes=0, opposite=0, sameInputParity=0, maxAt=0;
 let seen=new Map(), pair=null, first=null;
 for(let i=0;i+M<=g.length;i++){
   let lo=Infinity,hi=0;for(let j=i;j<i+M;j++){lo=Math.min(lo,g[j]);hi=Math.max(hi,g[j]);}
   if(hi===lo||((hi-lo)&1))continue;
   let h=(hi-lo)/2,middle=lo+h,t=[],has=false,opp=false;
   for(let j=i;j<i+M;j++){
     const v=g[j];
     if(v!==lo&&v!==hi&&v!==middle){t=[];break;}
     t.push(v);has||=v===middle;opp||=j>i&&Math.abs(v-g[j-1])===2*h;
   }
   if(!t.length||!has)continue;tapes++;
   let bit=0;
   for(let j=0;j<M;j++)if((j&(M-1))===j)bit^=+(t[j]!==middle);
   const val=apex(t.slice());
   if(val!==bit*h)throw Error("apex law");
   if(!opp)continue;opposite++;if(val)maxAt++;
   if((h&1)===0)sameInputParity++;
   if(!first)first=[p[i],t,val];
   if((h&1)===0&&!pair) {
     const key=t.slice().sort((a,b)=>a-b).join(",");
     if(!seen.has(key))seen.set(key,[null,null]);
     const a=seen.get(key);
     if(!a[bit])a[bit]=[p[i],t,val];
     if(a[0]&&a[1])pair=a;
   }
 }
 stats.push({M,tapes,opposite,sameInputParity,maxAt,first,pair});
}
report({primeCount:p.length,stats});
```
