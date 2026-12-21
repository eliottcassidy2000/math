# Zero versus one at the tiled apex: complementary wheel costs

Both choices of one common appended bit split the [tiled apex](https://github.com/eliottcassidy2000/math/blob/66ea16349a98ce4575ef0f559e5769ae60d465b2/research/weil-gilbreath-tiled-apex-selector-count-and-one-cell-collar.md) evenly. Their prime costs differ exactly: a zero moves the cutoff one block for primes 1 mod 3; a one leaves every q>=5 cutoff unchanged but forces slope divisible by 3. Requiring both costs combines those two restrictions. The zero collar now has **all four marked lifts on actual consecutive primes** for r=2, in every allowed common phase modulo 210 at the minimum slope 5.

## The collar-dependent wheel

In the [tiled union](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md), reduce an active prime q>=5 to four translates of J=[0,r−1] at 0,a,b,a+b, with a=1/3 and b=(1+M^−1)/3. The appended bit e adds the single residue r+e/(3M). For e=0 our previous cutoff follows from the two mandatory intervals and M=−1 sufficing whenever that pair plus r misses a residue.

For e=1, take M=−1, so the added residue is r−a and the four intervals reduce to the two mandatory ones. Write q=3s+1 or 3s+2 and let r0=q−||a||−1 be the last allowable r without a collar. At r0 the pair has exactly one hole. For q=3s+1, a=2s+1 and r0=2s; r0−a is q−1, already in the second interval. For q=3s+2, a=s+1 and r0=2s; r0−a=s−1, already in the first interval. At smaller r the two mandatory intervals leave at least two holes, so just one extra site cannot cover all. At larger r the two intervals already cover the wheel. Thus the one collar does not shift the forced cutoff above 3.

If **both** collars are offered, choose M=−1 again. At the last permissible r with a zero collar, there are two cases. For q=3s+2, r=r0, both singletons were already covered (for 0 use the second interval and for 1 the first). For q=3s+1, r=r0−1, the two holes are r and r+1. Zero fills the first and one lies at q−2, distinct from r+1. For earlier r the pair has at least three holes. Thus the common wheel for both palettes has exactly the q>=5 forced condition of the zero collar. At q=3, M=1 fails already; M=2 has half-offset palette {0,2}, so zero adds nothing but one exhausts it. M=0 passes either and their union. This proves the combined cost.

At the terminal depth D'=3r the appended cell has binomial coefficient 1; the two collars merely complement the apex for the same interior marked word. The new wheel condition is not encoded by this complement relation.

## Full seven-prime witnesses at slope 5

For two blocks the zero collar's candidate union is {0,10,12,22,30,40,42,52,60} in prime units. Its common root phases mod 210 are exactly 1,127,169 at slope 5. A smaller slope cannot pass even the uncollared candidate union. In each table row, the starts correspond to middle choice pairs (0,0),(1,0),(0,1),(1,1). The literal apex in half-offset units is 1,1,0,0.
```
1: 8944531, 9428581, 10721341, 38441341
127: 6011587, 1061677, 48848227, 6842137
169: 966379, 377749, 39866149, 22582939
```
For example start 966,379 uses primes 966379, 966389, 966401, 966409, 966419, 966431, 966439, and gives apex 1. Start 22,582,939 in the same phase gives 0. Every integer in all twelve 61-site witness intervals is checked by trial division below; the proof does not need to assume the sieve that found them was exhaustive. The slope-5 collared four-lift fibre is thus unconditional. At three blocks, locally minimal slopes are 20 (zero) and 60 (one or both); the full ten-prime fibre remains unverified.

[Fermat's reflected seams](https://github.com/eliottcassidy2000/math/blob/bd4f721dd0ec0fb33605b92bb3933768f60ecad3/research/fermat-gilbreath-reflected-end-pulses-common-wheel.md) also show that allowing two local options can raise the minimum common drift. [Gauss's interval frontier](https://github.com/eliottcassidy2000/math/blob/87b527707788857fbc56b8ce24257f1c14c1fdac/research/gauss-gilbreath-common-phase-seam-interval-frontier.md) concerns a range of possible seam placements, whereas we add two candidate points at one *fixed* terminal address. The [noisy apex read](https://github.com/eliottcassidy2000/math/blob/d23b1864f653c551e4706c137832a98c01019d62/research/nemenyi-gilbreath-fully-active-wheel-noisy-row-budgets.md) treats a different surviving set of words; here the apex partitions the 4-lift set but does not recover its other selector. Nothing here compares to the prime-2 leading wall.

```js

function R(n,p){return (n%p+p)%p;}
const fixed=[[1,[8944531,9428581,10721341,38441341]],[127,[6011587,1061677,48848227,6842137]],[169,[966379,377749,39866149,22582939]]];
function ptest(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const [ph,roots] of fixed)for(let bits=0;bits<4;bits++){
 let t=roots[bits],a=Array.from({length:7},(_,j)=>t+10*j+2*(j%3===1?(bits>>Math.floor(j/3)&1):+(j%3===2)));
 if(t%210!==ph)throw Error("phase");
 for(let k=t;k<=t+60;k++)if(ptest(k)!==a.includes(k))throw Error("consecutivity");
 for(let d=0;d<6;d++)a=a.slice(1).map((u,j)=>Math.abs(u-a[j]));
 if(a[0]!==2*(1^(bits>>1)))throw Error("apex");
}
for(let q of [5,7,11,13,17,19,23,29,31,37,41,43])for(let r=1;r<=q;r++)for(let mode=1;mode<=3;mode++){
 let found=false,cut=q-(q%3===1?(q-1)/3:(q+1)/3)- +(q%3===1&&(mode&1)!==0);
 for(let m=1;m<q;m++){
  let A=new Set();for(let j=0;j<r;j++)for(let t of [0,m,m+1,2*m+1])A.add(R(3*m*j+t,q));
  for(let b=0;b<2;b++)if(mode>>b&1)A.add(R(3*r*m+b,q));
  if(A.size<q)found=true;
 }
 if(found!==(r<cut))throw Error([q,r,mode]);
}

```
