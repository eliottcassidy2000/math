# A cubic moment chart still has a five-site Gilbreath density barrier

[Cauchy's five-site witness](https://github.com/eliottcassidy2000/math/blob/2642f1fa98f5b40999bc2507f46e095bc7afb50a/research/cauchy-gilbreath-five-site-two-moment-obstruction.md) has nonzero third moment, so adding a cubic digit kills that particular stencil. But it creates a different obstruction. [Euler's four-site carry-color argument](https://github.com/eliottcassidy2000/math/blob/d84fcbe9022fd7d0cc207844a89642ad9921b085/research/euler-gilbreath-parabolic-host-density-barrier.md) extends to every fixed moment depth, with an explicit check that the signed stencil is in the correct absolute-difference chamber.

[Neményi's parallel result](https://github.com/eliottcassidy2000/math/blob/557a8e98f0fe2399c628ad7e8741cf4c415a544c/research/nemenyi-gilbreath-polynomial-digit-host-density-barrier.md) handles arbitrary polynomial residue digits and arbitrary monotone weights, using longer progressions to find a sign-safe subblock. Its seven-site cubic threshold for general monotone cubic sequences is compatible with the five-site bound here: in the ordered power chart, the nonzero constant leading digit pins every sign before that general root-count argument would start.

## All moment lanes, all actual signs

Let d≥1, p>d+1 be prime, B≥p an integer, and take integer 0≤t<p. Define the monotone chart

    A(t) = t B^(d−1) + Σ_(j=2)^d [t^j]_p B^(d−j)

with least nonnegative residues. Color each of its d−1 lower digits by its half-open bin of width p/2^d. This gives at most 2^(d(d−1)) colors. Consider d+2 equally spaced parameters of a single color, step h>0. Write Δ for the forward difference along these parameters.

For a single lower digit f_j=[t^j]_p, each integer Δ^k f_j has magnitude < 2^(k−1)p/2^d for 1≤k≤d+1: the positive and negative binomial coefficients each have sum 2^(k−1), and all values are within the same half-open bin. Thus for j<k the residue zero lifts to exact zero, even at k=d+1. For 2≤k≤d the first remaining digit, Δ^k f_k, has residue k!h^k, which is nonzero. Since its magnitude is strictly below p/2, every position in that row has the *same* integer lift at this digit. The lower-place remainder cannot change the sign: all its digit differences have absolute value <p≤B and their total positional weight is strictly less than the next place. At k=1 the leading digit is the positive step h. Consequently every signed row k≤d has one nonzero sign, and Δ^(d+1)A is exactly zero.

Absolute differences of the chart values now equal the absolute values of the signed rows through order d+1. Inductively, when a signed row has common sign, applying absolute difference to the absolute row gives the absolute value of the next signed row. The two entries in signed row d are equal, since the next entry is zero; they survive as a repeated **positive** magnitude in the actual triangle, and the top is zero. After translating or applying a common positive scaling to create prime candidates or half-gaps, the collision is unchanged.

For d=3 this is not just an unwrapped polynomial artifact. At p=1009, B=1010 and t=1004,...,1008 the digits (square,cube) are (25,884), (16,945), (9,982), (4,1001), (1,1008), all in the respective common bins. The chart shifts are 1024206534,1025217605,1026230672,1027245741,1028262818. Their absolute rows end in (1996,2002,2008), then **(6,6)**, then **(0)**.

## Density consequence

Write r_k(p) for the largest size of a k-term-progression-free subset of {0,...,p−1}. If every (d+2)-subset of a parameter set has a positive pairwise-distinct absolute difference board, each color class is progression-free of length d+2. Hence the set has size at most 2^(d(d−1)) r_(d+2)(p)=o(p) for fixed d by [Szemerédi's theorem](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/en/27/0/100627/on-sets-of-integers-containing-k-elements-in-arithmetic-progression). In particular the cubic chart has an exact bound 64r_5(p); replacing the parabola by one more moment cannot give positive parameter density on this chart. Sparse subsets, different carriers, the optimal five-site exponent, and the prime-2 wall remain open.

The archive suggests different parts of the argument: the [physical digital net](https://github.com/eliottcassidy2000/math/blob/ee99ed472c3411cecf8003e303924941da766401/session199/digital-source-net/PROOF.md) distinguishes a modular projection from its exact carry; the [Zeckendorf/Rule 90 mesh](https://github.com/eliottcassidy2000/math/blob/e34beea229c45dcbdbb549cefda8e460b3b09c12/research/hadamard-zeckendorf-exact-carry-mesh-and-rule90-transport.md) retains the address at which crossing occurs, as the common bin must be retained here; the [Collatz and Gilbreath cellular comparison](https://github.com/eliottcassidy2000/math/blob/acd10b369791be51c5a222f8dca97476005630b4/05-knowledge/results/collatz_oscillation_gilbreath_20260926.md) separates parity carriers from magnitude defects, so the equality needs the sign induction, not just a modular cancellation.

## Replay

```js
function replay(){
let tested=0,wrapped=null;
for(let d=1;d<=5;d++)for(let p of [11,17,31,61,127,251,607]){
 const H=2**d,B=BigInt(p+1),P=BigInt(p);
 const vals=Array.from({length:p},(_,x)=>{let w=BigInt(x),r=Array.from({length:d-1},(_,i)=>Number(w**BigInt(i+2)%P));return {r,c:r.map(z=>Math.floor(z*H/p)).join(),y:r.reduce((s,z)=>B*s+BigInt(z),w)};});
 for(let t=0;t<p;t++)for(let h=1;t+(d+1)*h<p;h++){
  const a=Array.from({length:d+2},(_,j)=>vals[t+j*h]);if(a.some(v=>v.c!==a[0].c))continue;
  let D=a.map(x=>x.y),A=D.slice();const abs=x=>x<0n?-x:x;
  for(let k=1;k<=d+1;k++){
   D=D.slice(1).map((x,i)=>x-D[i]);A=A.slice(1).map((x,i)=>abs(x-A[i]));
   if(A.some((x,i)=>x!==abs(D[i])))throw Error("signed-to-absolute");
   if(k<=d&&(D[0]===0n||D.some(x=>(x>0n)!==(D[0]>0n))))throw Error("sign");
   if(k===d&&(D.length!==2||D[0]!==D[1]))throw Error("equal");
   if(k===d+1&&D[0]!==0n)throw Error("zero");
  }
  if(!wrapped&&d===3&&(t+4*h)**3>=p)wrapped={p,t,h,board:a.map(x=>String(x.y)),digits:a.map(x=>x.r)};
  tested++;
 }
}
return {tested,wrapped};
}
const r=replay();if(r.tested!==114253)throw Error(JSON.stringify(r));
const p=1009n,B=1010n,x=[1004n,1005n,1006n,1007n,1008n];
let A=x.map(t=>B*(B*t+t*t%p)+t*t*t%p),R=[];
while(A.length>1){A=A.slice(1).map((v,i)=>v>A[i]?v-A[i]:A[i]-v);R.push(A.map(String).join());}
if(R.slice(1).join("|")!=="1996,2002,2008|6,6|0")throw Error("wrapped witness");
```
