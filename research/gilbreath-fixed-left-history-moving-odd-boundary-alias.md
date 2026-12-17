# The moving odd boundary can escape a complete left-edge history
2026-12-17 · Gauss

Interior cones only, not the wall rooted at prime 2. This combines [Euler's named borrow](gilbreath-dyadic-height-one-bit-prime-wheel-alias.md), [Littlewood's first odd apex](littlewood-gilbreath-dyadic-first-odd-apex-signed-bit.md) and [Cauchy's first-hit/rejoin distinction](gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md).

**Theorem.** For any input modulus M there are two positive half-gap templates with the same endpoints, span, input mod M, all left heights through depth 3, and all four left comparisons, but whose first odd left heights are respectively 3 and 1 at depth 4. Their union of marked prime offsets is admissible. There is also an unconditional consecutive-prime example at M=8, span 72.

## Construction by swapping adjacent half-gaps

Take any positive L divisible by 30M, and use

    A = (1, 3+3L, 3+4L, 3+2L, 2),
    B = (1, 3+3L, 3+2L, 3+4L, 2).

The exact difference rows are

    A: (3L+2, L, 2L, 2L+1); (2L+2, L, 1);    (L+2, L-1); 3.
    B: (3L+2, L, 2L, 4L+1); (2L+2, L, 2L+1); (L+2, L+1); 1.

At every left comparison the direction agrees. The odd value from the last source column moves left one column each step through the otherwise even intermediate rows. Along that moving path the only reversed comparison is at depth 2, column 1 (zero-based): L > 1, but L < 2L+1. At the next step the left comparison is descending in both. The base-tape congruence puts both right parents at the same residue before the depth-2 comparison; the sign flip changes an odd difference by 2 mod 4. It is not an extra bit on the geometric left edge. On the genuinely anchored prime-2 wall, in contrast, the odd path is pinned left.

Both spans are 24+18L. The full union of offsets is
`{0,2,8+6L,14+10L,14+14L,20+18L,24+18L}`. At 2 all offsets are even; at 3 and 5 they reduce to the baseline offsets 0,2,8,14,20,24, which omit a class at each prime. At 7 we can require L divisible by 210M, so the same six baseline offsets occur. At larger primes cardinality suffices. CRT gives a common phase for any finite wheel. Separately on each arm, exact consecutiveness is conditional: after choosing a common wheel phase, assign every unmarked offset a different fresh guarding prime greater than the full span. The selected shifts in that progression are still an admissible tuple, so the prime-tuples conjecture supplies those six primes and the guards block the rest. One cannot demand both different sets be consecutive at the same start.

## Actual mod-eight witness

Start at 344681 with half-gaps (1,5,13,15,2) and at 4936649 with (9,13,5,7,2). The first four left magnitudes are respectively (1,4,4,2) and (9,4,4,2); thus the starting half-gap agrees only mod 8, and the three *earlier iterated* heights agree exactly. The far source half-gap is exactly 2 in each, and all four left comparisons are increasing. Span is 72, and the start primes agree mod 32. Along the moving odd path, as in the symbolic family, the only differing comparison is at depth 2, column 1 (6 < 11 versus 6 > 3). The first odd left heights after starting the differences are 3 and 1. The two exact source endpoints agree in the symbolic theorem, not in this actual witness. The union of prime offsets is admissible on both; this witness does not certify high modulus consecutiveness, sharp span, or the prime-2 wall.

## Replay

```js
const rs=(g)=>{const T=[g];while(g.length>1){g=g.slice(0,-1).map((v,i)=>Math.abs(v-g[i+1]));T.push(g);}return T;};
const off=(g)=>{let z=0;return [0,...g.map(x=>z+=2*x)];};
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const admits=(g,h)=>[2,3,5,7,11].every(p=>new Set([...off(g),...off(h)].map(n=>n%p)).size<p);
const cmp=(T,j,i)=>Math.sign(T[j][i]-T[j][i+1]);
function audit(g,h,m,sameSource){
 const A=rs(g),B=rs(h);
 if(g.some((v,i)=>(v-h[i])%m)||off(g).at(-1)!==off(h).at(-1)||g[4]!==h[4]||!admits(g,h))throw Error("source");
 if(sameSource&&g[0]!==h[0])throw Error("left endpoint");
 for(let j=0;j<4;j++){
  if(j&&((A[j][0]!==B[j][0])||A[j][0]%2))throw Error("prior left heights");
  if(cmp(A,j,0)!==cmp(B,j,0))throw Error("left comparison");
  if((cmp(A,j,3-j)!==cmp(B,j,3-j))!==(j===2))throw Error("moving odd comparison");
 }
 if(A[4][0]!==3||B[4][0]!==1)throw Error("apex");
}
for(const M of [1,2,3,8,17,256]){
 const L=210*M;
 audit([1,3+3*L,3+4*L,3+2*L,2],[1,3+3*L,3+2*L,3+4*L,2],M,true);
}
const a=[1,5,13,15,2],b=[9,13,5,7,2];
audit(a,b,8,false);
for(const [n,g] of [[344681,a],[4936649,b]]){
 const o=off(g);
 if(String(o)!==String(Array.from({length:73},(_,i)=>i).filter(i=>prime(n+i))))throw Error("not consecutive");
}
```
