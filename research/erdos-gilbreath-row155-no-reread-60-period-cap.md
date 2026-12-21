# A 60-period ceiling for distinct logical XORs at Gilbreath row 155

The [nine-block bank](https://github.com/eliottcassidy2000/math/blob/9364a059f987b802a3fb18b494050037f3b48286/research/nemenyi-gilbreath-row155-684-distinct-reads-walsh-trade.md) reaches distance 360 without repeating a logical XOR. [Lagrange's whole-palette bound](https://github.com/eliottcassidy2000/math/blob/ccfa574db06cd059882285f3e034706d8bb2ab32/research/lagrange-gilbreath-row155-nine-disjoint-uniform-blocks.md) leaves up to 75 exact periods if the seed is changed. The sharper bound is **60**, or uniform distance 2400, even for a single optimal uniform bank not assumed to decompose into smaller blocks. Both [marked four-spaces](https://github.com/eliottcassidy2000/math/blob/5f2c2a5e9fa2537fb083d9eb58cbedb17b201938/research/hardy-gilbreath-row155-two-four-spaces-new-residue-obstruction.md) can be filled to this bound simultaneously; the full pair constraints are not imposed by that relaxation.

## Fourier demand meets cut inventory

Equality in the cut-sum bound at distance 40k means length 76k, all cuts balanced and all pairs separated exactly 40k times. Restrict the mask palette to W=span(16,32,64,16384). Each of its nonzero vectors is a pair difference. Add 4k zero columns formally so each of the 15 nonconstant Walsh coefficients is 80k−2·40k=0. Inverting gives 5k appearances of each nonzero restriction and k of the zero restriction among the original columns.

In the normalized cut, consider the restriction taking value 1 on 64 and 0 on 16,32,16384. The seven fixed rows (including word 0) have two ones. The remaining rows split into four bits of even sum mod 2 on {2,4,8,14}, three bits of odd sum mod 2 on {128,1024,1216}, and six free bits. These are all the relations left after the restriction: each group explicitly corresponds to independent coordinate bits with one displayed dependence in each of the first two groups. Consequently the number of distinct balanced masks in this nonzero type is
$
[ z^8 ] (1+6z^2+z^4)(3z+z^3)(1+z)^6 = 300.
$
As each of the 5k demanded occurrences must be different, k≤60.

## Both chart marginals are compatible at 60

Record restrictions to W1=span(32,64,16,16384) and W2=span(32,64,128,1024), in the displayed bit order. Both have the same first two bits. Split into their four common phases. Each panel below is a 4×4 integer transportation table: it chooses how many of the available physical masks to take at each joint restriction.

```js
const chosen=[[[0,18,21,21],[18,70,106,106],[21,106,106,67],[21,106,67,106]],[[0,88,106,106],[88,36,88,88],[106,88,106,0],[106,88,0,106]],[[56,56,56,132],[76,132,36,56],[56,112,76,56],[112,0,132,56]],[[56,56,56,132],[76,132,36,56],[56,112,76,56],[112,0,132,56]]];
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const B=[[32,64,16,16384],[32,64,128,1024]];
const bit=x=>{let t=0;for(;x;x&=x-1)t^=1;return t;};
const span=b=>b.reduce((s,x)=>[...s,...s.map(y=>y^x)],[0]);
const diff=new Set(C.flatMap(x=>C.map(y=>x^y)));
if(B.some(b=>span(b).some(x=>!diff.has(x))))throw Error("missing difference");
const cap=chosen.map(T=>T.map(row=>row.map(()=>0)));
for(let m=0;m<32768;m++){
 if(C.reduce((s,x)=>s+bit(x&m),0)!==10)continue;
 const [i,j]=B.map(b=>b.reduce((s,x,k)=>s+(bit(x&m)<<k),0));
 cap[i&3][i>>2][j>>2]++;
}
if(cap[2][0].reduce((a,b)=>a+b,0)!==300)throw Error("rare type");
for(let r=0;r<4;r++)for(let i=0;i<4;i++){
 const want=r===0&&i===0?60:300;
 const T=chosen[r];
 if(T[i].reduce((a,b)=>a+b,0)!==want||T.reduce((s,row)=>s+row[i],0)!==want)
   throw Error("wrong marginal");
 for(let j=0;j<4;j++)if(T[i][j]<0||T[i][j]>cap[r][i][j])throw Error("beyond inventory");
}
```

This proves sharpness only for the two marginal charts, not for the full 190 pair distances: the chosen table does not enforce distances corresponding to differences outside W1∪W2. The gap between [Shannon’s 19 disjoint blocks with evolving trades](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) and the 60-period ceiling remains a finite design problem, not an infinite Gilbreath argument.

**Concurrent stronger bound.** [Weil’s pair-capacity certificate](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md) uses extra pair data to reduce the full-bank ceiling to 56 periods. The exact two-chart value remains 60, so it cannot certify the stronger full-bank bound.
