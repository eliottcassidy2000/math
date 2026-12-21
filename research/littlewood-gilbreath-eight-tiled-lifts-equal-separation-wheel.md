# The sharp equal separation for ordering the eight prime lifts

The [full actual nine-prime fibre](https://github.com/eliottcassidy2000/math/blob/91c41a49cd78f0a88c7d28e0118ee195e97ed559/research/littlewood-gilbreath-full-eight-tiled-prime-fibre-common-phase.md) gives eight separate prime windows at one phase. [Weil's four-chart test](https://github.com/eliottcassidy2000/math/blob/912f9f4d2fc5b47346ba604f411d456afde7393e/research/weil-gilbreath-four-collared-charts-equal-separation-wheel.md) asks for much more: their roots in one arithmetic progression. Applied to all eight charts with slope fixed at 5 and unit scale, the least disjoint locally admissible root spacing is **16,800**, attained in exactly **12** of the 40,320 orders. The least spacing is 80 times the four-chart minimum. No actual equally spaced starts are asserted.

## The lower bound does not need any of the choice bits

For every prime q≤7, a spacing D nonzero mod q makes the eight roots meet every residue. Therefore 210|D. The six mandatory offsets C={0,22,30,52,60,82} occur in every chart. Check C+D[0,7] mod each prime q≤71. For every D=210j with 1≤j≤79, this mandatory set already exhausts a prime: the first blocking primes are 11 for 58 spacings, 13 for 17, 17 for 3 and 19 for 1. This certifies the exclusion uniformly over all orders. Primes >72 cannot exhaust the 72 sites.

## Exactly twelve orders at the first spacing

Use bit 0 at the first choice, bit 1 at the second and bit 2 at the third. Count common root phases by multiplying the local hole counts at all primes through 71. These are CRT counts, not probabilities of prime realization.

| Order | Root phases modulo the primorial through 71 |
|:---|---:|
| 27356104 | 14,631,321,600 |
| 35742016 | 6,439,305,600 |
| 35742106 | 18,299,736,000 |
| 37256104 | 10,339,617,600 |
| 37652014 | 17,971,200,000 |
| 37652104 | 43,535,232,000 |
| 43756021 | 6,439,305,600 |
| 47356021 | 18,299,736,000 |
| 63752401 | 17,971,200,000 |
| 67342105 | 14,631,321,600 |
| 67342501 | 10,339,617,600 |
| 67352401 | 43,535,232,000 |

Reflection pairs the orders: reverse the order and complement and reverse the three bits of each ID. For example the two maximizing orders, 37652104 and 67352401, are paired. This follows by reflecting the entire offset interval about its midpoint, sending each choice at 10+30i or 12+30i to its opposite in the reflected block.

For order 37652104 an explicit allowed starting residue is 494993279807241430269231241 modulo 557940830126698960967415390. Taking one distinct fresh prime exceeding the span 117,682 for each of the 58,770 omitted even offsets supplies compositeness guards across the entire interval. The guards do not divide any retained form identically. Under Dickson the resulting admissible family would give **72 consecutive primes**, including across the inter-block gaps. This is conditional and much stronger than the independently observed eight windows.

## Replays

The first replay prunes using the mandatory set before ordering any choices; the recursive pass adds the chosen residues one chart at a time and abandons a branch as soon as a prime is exhausted. Independently, unrestricted permutation enumeration at 16,800 with direct residue sets gives exactly the twelve orders above.

```js
const census=function(cap){const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71],S=[0,22,30,52,60,82], chart=Array.from({length:8},(_,m)=>[...S,...[10,40,70].map((a,i)=>a+2*((m>>i)&1))]),F=P.map(q=>(1n<<BigInt(q))-1n);let blank=0,counts=[],first;
for(let D=210;D<=cap;D+=210){const C=P.map((q,i)=>{let v=0n;for(let j=0;j<8;j++)for(const x of S)v|=1n<<BigInt((x+j*D)%q);return v});if(C.some((v,i)=>v===F[i])){blank++;continue;}let X=P.map((q,i)=>Array.from({length:8},(_,j)=>Array.from({length:8},(_,m)=>chart[m].reduce((z,x)=>z|(1n<<BigInt((x+j*D)%q)),0n)&~C[i]))),hits=0,best=0n,bO=[],bH=[],ord=[];
function test(j,used,cv){if(j===8){hits++;let c=1n,holes=[];for(let i=0;i<P.length;i++){let h=F[i]^cv[i],n=h.toString(2).split("1").length-1;holes.push(n);c*=BigInt(n);}if(c>best){best=c;bO=ord.slice();bH=holes;}return;}for(let m=0;m<8;m++)if(!(used>>m&1)){let y=[],ok=true;for(let i=0;i<P.length;i++){let z=cv[i]|X[i][j][m];if(z===F[i]){ok=false;break;}y.push(z);}if(ok){ord.push(m);test(j+1,used|1<<m,y);ord.pop();}}}
test(0,0,C);counts.push([D,hits]);if(hits){first={D,hits,best:best.toString(),bO,bH,blank,counts};break;}}return first??{blank,counts}};
const out=census(16800);
if(out.D!==16800 || out.hits!==12 || out.blank!==79 || out.best!=="43535232000") throw Error(JSON.stringify(out));
```
