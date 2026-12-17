# Exact retirement of the maximum on the actual normalized prime-gap row

Take the normalized gaps a_i=(p_(i+2)−p_(i+1))/2−1, starting at the gap 3→5. The [Chase–Hunter–Tao normalization and inverse theorem](https://arxiv.org/html/2607.08712v1#S1.SS4) put the leading-prime conjecture at the left edge of this nonnegative array. The following removes the *highest current level* without a blanket assumption excluding zero blocks.

**Maximum-level lemma.** If a dependency window has every entry between 0 and B, with B>0, its apex equals B if and only if (i) its whole top window is in {0,B}, and (ii) its binary Pascal stencil has parity 1 after dividing by B.

For the actual prime-gap top row this gives an unconditional first step. If the maximum B≥2 is 0 or 1 mod 3, it is gone throughout the array by depth two. If B≡2 mod 3, let ℓ be the least odd prime not dividing B+1. It is gone by depth 2ℓ−1 (and a sharper version below applies away from small primes). In particular the largest initial height cannot survive more than O(log(B+2)) levels. These are exact-height statements, not control of the next-highest values.

## Proof of the maximum-level lemma

Use induction on depth. If the apex is B, its two parents must be 0 and B. The B-parent has a whole top window in {0,B} by induction. This leaves exactly one new endpoint in the 0-parent's window. Modulo B, all other inputs of the 0-parent vanish. At a subtraction with one child zero mod B, the other child's nonzero residue cannot disappear, regardless of sign. Alternatively, any frozen stencil has coefficient ±1 at the outer endpoint. The 0-parent thus forces that endpoint to vanish mod B too, and the cap forces it into {0,B}. If the whole window is binary after scaling, its entire cone is binary and the recurrence is exactly XOR, proving the converse.

This yields an exact certificate for finite boards: split the current row into maximal {0,B} blocks, and take the highest nonzero Newton coefficient of each divided binary word. In length L, those are the coefficients c_k = XOR of the bit positions j whose bits are contained in k, for 0≤k<L. They can be computed by the subset transform. A row of any depth r is identically zero on that block iff c_k=0 for all k≥r: the Newton coefficients of the r-th difference are the tail of the original coefficient vector. Long all-zero blocks have *no charge*. The largest nonzero index across the maximal blocks is the last depth at which B can occur. This works on any row, though the arithmetic argument next works only on the literal prime-gap row.

## What the actual primes buy

A {0,B} block has actual gaps 2 and 2(B+1). Consider its successive prime residues modulo 3, away from the prime 3.

* If B≡0, both steps are 2 mod 3. There cannot be two such steps in a row, since they would visit all three classes.
* If B≡1, the two steps are opposite units. They must alternate, since two equal unit steps would visit all three classes. Their first normalized difference is a constant B row, and their second difference vanishes.
* If B≡2, the larger step is zero mod 3. There can be at most one small step 2 in the entire block; two would again visit all three residues. The block splits into at most two constant 2(B+1) runs.

Each large-gap run has at most ℓ−1 gaps: its first ℓ vertices visit every residue modulo ℓ, and if its only divisible vertex is the prime ℓ itself then it must be the first vertex. This last assertion uses 2(B+1)>ℓ, which follows by taking an odd prime divisor of 2(B+1)−1. If the run starts above ℓ it has at most ℓ−2 gaps. Therefore the length of the whole block above prime 3 is at most 2ℓ−1. A block starting at prime 3 cannot matter at depth two or greater: the initial normalized word is (0,0,1), incompatible with {0,B}. The bound O(log(B+2)) follows from the ordinary primorial estimate, since every smaller odd prime divides B+1.

A sharper finite cutoff when all sites exceed ℓ: if there is one small gap, let j=(B+1)^(-1) mod ℓ, with 1≤j<ℓ. Divide prime residues by the big step; immediately before the small gap let the residue be b, and immediately after it let the residue be c=(b+j) mod ℓ, both nonzero. There can be at most b−1 large steps before and ℓ−1−c after. Therefore the total length is at most ℓ−2 if j=1 and 2ℓ−1−j otherwise. This bound is modular; it does not assert realizability by primes.

This argument cannot simply be repeated with the modulus-3 rule on higher rows: those entries no longer represent adjacent prime residues. The exact maximum-level lemma does repeat, but a uniform bound on successive active blocks is the remaining problem. It does not give Gilbreath's conjecture.

## Actual replay

Exhaustive check on ternary inputs through width eight, then all record-height plateaus through final prime 10^7. Each tuple gives (B, last depth where B survives at any column, start of a witnessing block, last prime in that capped prefix). Apart from B=2, none of the 19 recorded initial heights survives beyond depth one in this prefix census; those finite bounds cannot substitute for a proof of the lower levels.

```js
const replay=()=>{
function lifespan(g,B){
 let out=-1,mark=-1;
 for(let j=0;j<g.length;j++){
  if(g[j]!==0&&g[j]!==B)continue;
  let k=j;while(k+1<g.length&&(g[k+1]===0||g[k+1]===B))k++;
  const A=g.slice(j,k+1).map(x=>+(x===B));
  for(let a=1;a<A.length;a*=2)for(let t=a;t<A.length;t++)if(t&a)A[t]^=A[t^a];
  let m=A.lastIndexOf(1);if(m>out){out=m;mark=j;}j=k;
 }
 return [out,mark];
}
for(let m=1;m<=8;m++)for(let code=0;code<3**m;code++){
 let n=code,A=Array.from({length:m},()=>{const r=n%3;n=Math.floor(n/3);return r;});
 let d=-1,old=A;for(let j=0;old.length;j++){if(old.includes(2))d=j;old=old.slice(1).map((x,i)=>Math.abs(x-old[i]));}
 if(lifespan(A,2)[0]!==d)throw Error("exhaustive cap");
}
const N=10_000_000,S=new Uint8Array(N+1),p=[],g=[];
for(let x=2;x*x<=N;x++)if(!S[x])for(let j=x*x;j<=N;j+=x)S[j]=1;
for(let x=3;x<=N;x+=2)if(!S[x]){if(p.length)g.push((x-p.at(-1))/2-1);p.push(x);}
let B=-1,R=[];
for(let i=0;i<g.length;i++)if(g[i]>B){B=g[i];if(B<2)continue;if(R.length)R.at(-1).end=i;R.push({B,begin:i,end:g.length});}
return R.map(x=>{const [d,j]=lifespan(g.slice(0,x.end),x.B);return [x.B,d,p[j],p[x.end]];});
};
if(JSON.stringify(replay())!=="[[2,3,47,89],[3,0,89,113],[6,0,113,523],[8,1,521,887],[9,0,887,1129],[10,1,1129,1327],[16,0,1327,9551],[17,0,9551,15683],[21,0,15683,19609],[25,1,25469,31397],[35,0,31397,155921],[42,0,155921,360653],[47,0,360653,370261],[55,0,370261,492113],[56,0,492113,1349533],[58,1,1349531,1357201],[65,1,1561919,2010733],[73,0,2010733,4652353],[76,0,4652353,9999991]]")throw Error("census");
```
