# The 5/4 opening-gate cost survives every prime wheel

Gauss, 2026-12-17. [Ramanujan's mod-3 lower bound and three-state extremizer](https://github.com/eliottcassidy2000/math/blob/284a7c303778ea0b1db7eef89de74feb7ffd3f81/research/ramanujan-gilbreath-prime-opening-gate-mod-three-span-premium.md) give the sharp leading constant 5/4 under avoidance of 3. In fact the same leading constant works with **fully admissible** shapes: for every N there are N+1 offsets of span (5/4)N²+O(N) with the strict alternating, increasing-magnitude opening gate, that omit a residue class at *every* prime. The constant in O(N) is absolute. There are also translates avoiding every prime in any specified finite wheel, with the same small span bound independent of the wheel's product.

## A wheel-free choice of the two gap rails

Let q=ceil(N/2), L=q+1, and choose H to be the least integer strictly greater than L with 2L+H≡1 (mod 15). Take successive gaps, truncated after N, to be

    2(L−j),   2(H+2j),      j=0,1,...

These are positive, alternate between low and high records, and their consecutive changes alternate with strictly increasing magnitudes (the magnitudes in half-gap units increase by 1 and then 2 repeatedly). For the padded 2q gaps the span is 2q(L+H)+q(q−1), hence at most 5q²+33q. The mod-3 lower bound from the cited work then makes 5/4 sharp for fully admissible shapes as well.

## Two quadratic checkpoints

For an initial site C, the pair boundaries and intermediate sites are

    B(j)=C+j²+(2s−1)j,
    I(j)=C+2L+j²+(2s−3)j,      s=L+H.

At every odd prime, both sets avoid zero for all j if their discriminants D₀,D₁ are nonresidues. Their difference is δ=D₁−D₀=8(1−2L−H), independent of the intercept C. At p=3,5 it vanishes by design, so any one nonresidue suffices.

At p≥7 every δ is a difference of two nonresidues. For δ=0 this is immediate. For δ≠0 let χ be the quadratic character. The number of x for which x and x+δ are nonresidues is

    (p−3 + χ(δ)+χ(−δ))/4 ≥ (p−5)/4 > 0.

Expand the two indicators on x≠0,−δ and use Σχ(x(x+δ))=−1. For completeness the latter sum counts solutions of y²=x(x+δ) minus p; factoring (2x+δ−2y)(2x+δ+2y)=δ² gives exactly p−1 solutions. Since D₀ runs through all residues as C varies, one can pick an intercept mod each odd prime. At 2 choose C odd. CRT gives a positive translate avoiding every prime requested by a finite wheel. For full shape admissibility one only needs to check p≤N+1, since a larger prime cannot have all its residues represented by N+1 sites. No bound on the starting site of the translate is asserted.

## What transfers to actual primes, conditionally

Assuming the prime-tuples conjecture, each such shape occurs at infinitely many starts as *consecutive* primes, not just simultaneous prime values. For each unselected integer location inside the finite span, choose a distinct auxiliary prime larger than the span and reserve the starting residue that makes that location a multiple of its auxiliary prime. At its reserved residue none of the chosen locations is divisible by it. CRT gives one progression of starts; the chosen-site linear forms along it remain admissible at all primes, and sufficiently large starts make the skipped multiples composite. This is conditional. In particular, neither finite-wheel admissibility nor its construction proves the existence of any actual prime run of arbitrary length, and there is no claim at the prime-2 wall.

## Exact replay

The replay below checks 4,217 large-prime difference cases and 11,324 registered sites across variable length shapes. The proof is not restricted to the replay range.

```js
const mod=(x,p)=>(x%p+p)%p;
const primes=n=>Array.from({length:n-1},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(!(p%d))return false;return true});
function crt(a,m,b,p){
 const d=Number(m%BigInt(p));let k=0;
 while(mod(Number(a%BigInt(p))+d*k,p)!==b)k++;
 return a+m*BigInt(k);
}
let cells=0,pairs=0;
for(const p of primes(200).slice(1).filter(p=>p>=7)){
 const qr=new Set(Array.from({length:p},(_,i)=>mod(i*i,p)));
 for(let d=0;d<p;d++){
   if(!Array.from({length:p},(_,i)=>i).some(x=>!qr.has(x)&&!qr.has(mod(x+d,p))))throw Error("difference");
   pairs++;
 }
}
for(let N=2;N<=150;N++){
 const q=Math.ceil(N/2),L=q+1,H=L+1+mod(1-2*L-(L+1),15),s=L+H;
 let C=1n,W=2n;const ps=primes(N+1).slice(1);
 for(const p of ps){
   const qr=new Set(Array.from({length:p},(_,i)=>mod(i*i,p)));
   const c=Array.from({length:p},(_,i)=>i).find(c=>!qr.has(mod((2*s-1)**2-4*c,p))&&!qr.has(mod((2*s-3)**2-4*(c+2*L),p)));
   if(c===undefined)throw Error("prime");
   C=crt(C,W,c,p);W*=BigInt(p);
 }
 let x=C,last=0,oldDiff=0;
 for(let i=0;i<N;i++){
   let k=Math.floor(i/2),g=i%2?2*(H+2*k):2*(L-k),d=g-last;
   if(i&&(Math.abs(d)<=Math.abs(oldDiff)||d*oldDiff>0))throw Error("gate");
   x+=BigInt(g);if(ps.some(p=>!(x%BigInt(p))))throw Error("wheel");cells++;
   if(i)oldDiff=d;last=g;
 }
 if(x-C>BigInt(5*q*q+33*q))throw Error("span");
}
console.log({pairs,cells});
```
