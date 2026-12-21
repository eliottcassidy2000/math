# One missing cell in a two-column Gilbreath shore board

[Euler's five-site unequal-shore case](https://github.com/eliottcassidy2000/math/blob/d213fa931996a79930d81828118a647732b6a8a1/research/euler-gilbreath-unequal-shores-full-grid-and-five-site-defects.md) has an all-width extension. For k≥3, there are exactly **2(k−1) marked charts** with nonzero binary third row at the one-cell defect of a k-by-2 board. All occur at column displacement d=1 in index units, with the missing cell duplicating an observed index. The number of charts before imposing any height restriction is **2(σ(k)+σ(k−1)+τ(k−1)−k)**. Here σ sums divisors and τ counts them.

## The residue-class matching

Let L=2k−1 and write the two columns as A and A+d with |A|=k and d>0. The complete column forces integral differences among the old levels in index units; a shared level forces integral displacement. All cells cover [0,L−1] plus one surplus j, counted with multiplicity. A level a acts as the edge between a and a+d. In each residue modulo d every covered index has degree one, except the possible duplicate, which has degree two. An external j must be adjacent along its residue path, as otherwise it is isolated. Exactly one residue path must have odd size m before adding the surplus; every other path must pair consecutively. If the surplus is internal, it must be at an odd zero-based position on that odd path: scan from the first index, and the degree-two vertex must already have an incoming edge. Its outgoing edge then switches the pairing, and either incident cell can be retained. If the surplus is external, either end of the odd path can be extended, each in one way.

We have d<L since at least one level is used in both columns. For d>1 the residue sizes differ by at most one, so exactly one is odd iff L≡±1 mod 2d, equivalently d divides k or k−1. The number of charts on the repaired path is m+1: two outside choices plus twice (m−1)/2 inside. For d dividing k this is 2k/d; for d dividing k−1 it is 2(k−1)/d+2. Both give 2k for d=1, so count it once. This proves the divisor-sum formula. Keeping both choices at a doubled index is the [marked matrix register](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves) rather than counting the unmarked support.

## The height constraint

Write a_i=i−d b_i where the binary b_i records which column was chosen; put g=gcd of differences of A. The *normalized third row* takes the absolute second curvatures of a and then their successive absolute differences, divided by g. This is the actual third row on the increasing affine carrier, because the linear trend cancels in the second differences. It is d/g times the literal binary third row of b, by [Shannon's binary third-row identity](https://github.com/eliottcassidy2000/math/blob/771f1b630a9e30f100b9d0b35d548177e82f97e0/research/shannon-gilbreath-two-shore-exact-binary-depth-three-language.md). Nonzero binary output therefore requires g=d.

If d>1, A meets every residue modulo d: the covered interval does, and shifting a column by d preserves residue. Thus g cannot equal d. If d=1, an outside repair leaves a fully alternating b, giving zero. Every inside repair produces exactly one equal pair in an otherwise alternating b. The old levels then include consecutive levels, so g=1. A four-site window crosses the break with one site on one side and three on the other (L≥5), giving odd XOR and hence a nonzero third row. There are k−1 interior repairs, each with two marked choices. This classifies the geometric carriers, not their unconditional realizations on consecutive primes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const sum=a=>a.reduce((x,y)=>x+y,0);
const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
for(let k=3;k<=35;k++){
 const L=2*k-1;let all=0,positive=0;
 for(let d=1;d<L;d++)for(let j=-d;j<L+d;j++){
  const A=new Set();let ok=true,lo=Math.min(j,0),hi=Math.max(j,L-1);
  for(let i=lo;i<=hi;i++){
   const f=Number(i>=0&&i<L)+Number(i===j)-Number(A.has(i-d));
   if(f===1)A.add(i);else if(f!==0){ok=false;break}
  }
  if(!ok||A.size!==k||[...A].some(i=>i+d>hi))continue;
  const copies=j>=0&&j<L?2:1;all+=copies;
  const levels=[...A],g=levels.reduce((s,x)=>gcd(s,Math.abs(x-levels[0])),0);
  for(let pick=0;pick<copies;pick++){
   const a=Array.from({length:L},(_,i)=>i===j&&pick?i-d:A.has(i)?i:i-d);
   const r=a.slice(2).map((x,i)=>Math.abs(x-2*a[i+1]+a[i]));
   const z=r.slice(1).map((x,i)=>Math.abs(x-r[i]));
   if(z.every(v=>v===0||v===g)&&z.some(v=>v===g)){
    if(d!==1||j<0||j>=L||j%2!==1)throw Error("unexpected binary chart");
    positive++;
   }
  }
 }
 if(all!==2*(sum(div(k))+sum(div(k-1))+div(k-1).length-k)||positive!==2*(k-1))throw Error("count at "+k);
}
console.log("checked through k=35");
```
