# A signed four-shore certificate caps repeat-free uniform row-155 packing at 56 blocks

[Shannon's nineteen disjoint banks](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) use distinct effective XORs on the rank-15 language. Here is an upper bound of **56** blocks of 76, irrespective of the symmetry, trades, or partition into blocks. It concerns distinct *logical cuts* (two physical masks inducing the same cut count as one) and exactly uniform balanced designs, not arbitrary nonuniform fault banks.

Index the 20 feasible words by the existing order. Keep only four named shores:
    A={2,3,4,5}, W={0,8}, F={1,11,12,15,16,17}, K={7,9}.

For an allowed balanced cut, write c(X,Y) for the number of ordered cross-shore pairs in X×Y whose bits disagree. In particular c(A,A) counts each disagreeing internal pair twice. Give a cut score
    s = -3 c(A,W) + c(A,F) + c(A,A) - 2 c(A,K).
If all pair distances are D then the total score is (-3·8+24+12−2·8)D = -4D. But across the full legal cut pool the total *negative capacity* is 9,040: the negative score classes are -8,-16,-24,-32,-40 with multiplicities 330,15,135,90,1. No subset can have total score below −9,040. Hence D≤2,260. For the uniform balanced case D must be divisible by 40 by the marked four-space and cut count, so D≤2,240. This is a packing bracket of 19–56; simply counting the 6,004 cuts gives 79.

The signed score can be checked directly without any LP or search certificate:
```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const [A,W,F,K]=[[2,3,4,5],[0,8],[1,11,12,15,16,17],[7,9]];
function p(x){let z=0;while(x){x&=x-1;z^=1}return z;}
let hist={};
for(let m=0;m<32768;m++){
  const b=C.map(x=>p(m&x));
  if(b.reduce((s,x)=>s+x,0)!==10)continue;
  const c=(X,Y)=>X.reduce((s,i)=>s+Y.reduce((t,j)=>t+(b[i]^b[j]),0),0);
  const k=-3*c(A,W)+c(A,F)+c(A,A)-2*c(A,K);
  hist[k]=(hist[k]||0)+1;
}
if(Object.values(hist).reduce((x,y)=>x+y,0)!==6004)throw Error('pool');
if(Object.entries(hist).reduce((s,[k,n])=>s+Math.max(0,-k)*n,0)!==9040)throw Error('capacity');
```

## Sharpness over fractional cut usage

For the [20 ordered orbit types](https://github.com/eliottcassidy2000/math/blob/3fcc267a711e6fd17b994a945cb1cb3d4c453ad2/research/gilbreath-row155-uniform-relaxation-76.md), the total loads below, divided evenly among the cuts of each orbit, give distance exactly 2,260 on every pair. Each per-cut load is in [0,1]. All 190 equations were checked with integer arithmetic after multiplying by the LCM of the orbit sizes. Thus an unrestricted fractional capacity bound cannot beat 2,260.
```
0101215:204 0011116:0   0011134:90  0211114:135 2011114:475
0101233:240 2101213:1168 0101035:24  2101015:406 2101033:218
0211132:90  0011332:15  2011132:445 2000224:657 0200224:105
0211330:1   2000026:21  2011330:0   0200026:0   0000226:0
```
The analogy with the arithmetic comparison tensor is literal here: the signed contraction of the cut-pair incidence tensor measures capacity on the named seams, whereas the integral four-space side forces the rounding from 2,260 to 2,240. This is not a statement about infinite prime adjacency or a proof of Gilbreath.
