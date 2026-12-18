# Two signed collars miss the first unsigned hit at exactly five gaps

Use the half-gaps between consecutive odd primes as the source row. At every step replace adjacent cells by their absolute difference. The **two signed collars** mean the signs (including zero) of the right parent minus the left parent at the first and last gate of each row. The **first hit** is the first positive depth at which the left magnitude exceeds 1. In the examples every earlier positive-depth left magnitude is exactly 1.

## Consecutive-prime witnesses

| Consecutive primes | Half-gaps | Left magnitudes, depths 1–4 |
|---|---|---|
| 6375133, 6375139, 6375143, 6375151, 6375191, 6375197 | (3,2,4,20,3) | (1,1,13,0) |
| 1154233, 1154239, 1154243, 1154267, 1154291, 1154297 | (3,2,12,12,3) | (1,9,1,0) |

Full span 64, identical endpoint half-gaps, identical half-gap residues modulo 8. The left comparison word in both is `-++0`; the right is `-+-0`. Even the exact first left height and terminal apex agree. The first hit is depth **3 versus 2**. Their union of translated offsets is admissible: modulo 2,3,5,7 its residues omit 1,2,2,5 respectively; above 7 there are at most seven offsets. These are separate consecutive-prime occurrences, not simultaneous occurrences at one origin.

**Minimal width with these controls.** At width at most four, fix the first and last source values and sum; require depth-one left magnitude 1. Its comparison sign fixes the second source value to be the first plus or minus 1. With at most four sites this determines the whole source. Thus the example attains the first possible width, independently of wheel or primality constraints. The minimum claim concerns width, not full span or starting prime.

## Arbitrary precision, including odd wheel primes

For any modulus M, take m a positive multiple of 105M, and put
```
A = (5,4,6,6+2m,5)
B = (5,4,6+m,6+m,5).
```
The difference triangles below the source are
```
A: (1,2,2m,2m+1); (1,2m−2,1); (2m−3,2m−3); (0)
B: (1,m+2,0,m+1); (m+1,m+2,m+1); (1,1);     (0).
```
The endpoint letters and span agree exactly, source letters agree mod M, and the full edge comparison words are unchanged. Both terminal apexes are exactly zero. For p=2,3,5,7 all offsets of their union reduce to the baseline offsets (0,10,18,30,42,52), which omit at least one class at each prime. At larger primes there are only seven offsets. This gives a *common* admissible wheel phase at any precision. Dickson's conjecture would make each arm occur consecutively by independently guarding its omitted offsets with fresh primes; the all-precision admissibility proof does not use Dickson or imply those occurrences.

The shortest seam repair on this width-five fiber is one Boolean comparison at the **interior** gate: `|g[2]−g[1]| ≥ 3`. Indeed the second wall magnitude is `|1−|g[2]−g[1]||`, which exceeds 1 exactly there. This bit distinguishes the two examples; it is not a claim that one bit suffices for arbitrary deeper hits.

## Extra test: even every sign can agree on a prime subsequence rooted at 2

On (2,3,5,7,Q,P), the prefix right edge before appending P is
`(Q,Q−7,Q−9,Q−9,Q−10)` for Q≥11. Choose a common prime P>5Q−35. Each gate newly introduced by the last source then has increasing sign: its moving right value remains greater than the next right-edge entry of the old triangle because P exceeds the sum of all five entries. The old triangle also has a fixed complete sign word for all Q≥11. Consequently Q=11 and Q=107, P=1009 give the very same sign at **every** gate, and the same input mod 32, with a common exact final source. The walls are (1,1,1,1,989) and (1,1,1,97,509). Width six is minimal in this anchored same-terminal-prime model when both tapes first hit strictly after depth 3: unit heights at depths 1–3 force 2,3,5,7 by direct inversion (the only larger prime option at the third step is 7, since the other candidate is 9). With at most five sources the common terminal prime then fixes the tape. These are prime subsequences and deliberately omit primes. No counterexample to the actual prime-2 wall follows.

The comparison cones build on [the first-hit/rejoin distinction](https://github.com/eliottcassidy2000/math/blob/4b3d6e3df6782221339089a872abd2cc8453dd5b/research/gilbreath-dyadic-first-hit-and-rejoin-consecutive-prime-witnesses.md), [width-five valuation aliases](https://github.com/eliottcassidy2000/math/blob/c1beb6091f4391799a38c875928a3cc2872f094c/research/gilbreath-unsigned-first-drop-moves-under-identical-valuation-triangles.md), and the [curried Pascal horizon](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md). The distinction here is between the *orientations of the two exterior paths* and the *unsigned magnitude arriving from the interior*. A future matching apex certifies neither past history.

## Integer replay

```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function trace(a) {
 let L=[],R=[],S=[],w=[];
 while(a.length>1){
  const s=a.slice(1).map((v,i)=>Math.sign(v-a[i]));
  L.push(s[0]);R.push(s.at(-1));S.push(...s);
  a=D(a);w.push(a[0]);
 }
 return {L,R,S,w};
}
function prime(n) {
 if(n<2)return false;
 for(let d=2;d*d<=n;d++)if(n%d===0)return false;
 return true;
}
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function offsets(g){let s=0;return [0,...g.map(v=>s+=2*v)];}
function compare(A,B,answers,M){
 const x=trace(A),y=trace(B),a=offsets(A),b=offsets(B);
 eq(x.L,y.L);eq(x.R,y.R);eq(a.at(-1),b.at(-1));
 eq([A[0],A.at(-1)],[B[0],B.at(-1)]);
 eq(A.map(v=>v%M),B.map(v=>v%M));
 eq(x.w.at(-1),y.w.at(-1));eq(x.w[0],1);eq(y.w[0],1);
 eq([x.w.findIndex(v=>v>1)+1,y.w.findIndex(v=>v>1)+1],answers);
 for(const p of [2,3,5,7])if(new Set([...a,...b].map(v=>v%p)).size===p)throw Error("wheel");
}
const A=[3,2,4,20,3],B=[3,2,12,12,3];compare(A,B,[3,2],8);
for(const [g,p] of [[A,6375133],[B,1154233]]){
 const o=offsets(g);
 eq(Array.from({length:o.at(-1)+1},(_,j)=>j).filter(j=>prime(p+j)),o);
}
for(const M of [1,2,8,21,105,256,1024]){
 const m=105*M;compare([5,4,6,6+2*m,5],[5,4,6+m,6+m,5],[3,2],M);
}
const a=[2,3,5,7,11,1009], b=[2,3,5,7,107,1009];
eq(a.every(prime)&&b.every(prime),true);
eq(a.map(v=>v%32),b.map(v=>v%32));eq(trace(a).S,trace(b).S);
eq([trace(a).w,trace(b).w],[[1,1,1,1,989],[1,1,1,97,509]]);
```
