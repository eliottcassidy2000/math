# All local common-phase counts for the adaptive five-site collar

[Hadamard's minimum drift rule](https://github.com/eliottcassidy2000/math/blob/c3d9861463b6fb8eda0441300c39d06bfa6f9563/research/hadamard-gilbreath-five-site-apex-wheel-phase-and-forced-primes.md) needs only to ask whether at least one phase survives. The full phase-count histogram has an exact formula. It keeps the selector addresses, in the sense of the [deleted-cell atlas entry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/deleted-tensor-cell-and-projected-curvature.md), but the histogram of their shifted overlap has a simpler interval form.

Let the tape have r blocks and n=5r+c sites, with the collar c in {0,1,2}. At a prime p>n with active drift, put d=p-n, and write t for the inverse drift mod p. The baseline holes are [n,p-1]; raised-offset contributions hit those holes at the translates of 2,7,...,5r-3 by t. Write X(t) for the number of holes filled. The number of common phases is d-X(t).

For j>=1 put v=max(0,d-5(j-1)). The number of nonzero inverse drift classes with X(t)>=j is
```
T_j = v + (r-j) min(5,v),  1<=j<=r;
T_j = 0,                  j>r.
```
Thus the full histogram is T_j-T_{j+1} at X=j>0, and p-1-T_1 at X=0. The mean of X over active drifts is rd/(p-1), since each of the r marks crosses exactly d holes and t=0 crosses none. The worst surviving count is d-min(r,ceil(d/5)), the best d. For d<=5 only two values occur: d-1 phases at rd slopes and d phases at the remaining p-1-rd slopes.

## Proof

Think of an interval of d consecutive residues sliding over the fixed selector set. Its long cyclic step from the last mark back to the first has length d+c+5>d, so no such interval can contain marked points on both sides of that step by crossing it. An interval containing j marks must therefore contain j ordinary consecutive marks. For each of the r-j+1 choices of the first mark there are v overlapping interval starts that contain those j consecutive marks. These sets are intervals translated by 5. Their union is v plus min(5,v) for every later interval. The union can be counted on the line: from the first interval start to the last the number of lattice positions is at most d+5(r-1)<p. None of those intervals counts t=0, where all raised marks are inside the baseline interval. The same proof works for any equally spaced selector register provided the wraparound step exceeds the hole-window length.

## Density across whole families

For adaptive padding c=(0,2,1,0)[r mod 4], divide the drift by the forced odd primorial Q through n. Every resulting multiplier passes except when p=n+1 is prime; that exceptional prime corresponds exactly to p=5r+1≡1 mod 20. Then d=1 and precisely r active residue classes fail. Including the inactive class, the passing fraction is exactly 1-r/p=4/5+1/(5p). For r=104, p=521, the 520 active classes split as 104 with zero phases and 416 with one. This count does not tell whether the particular multiplier 1 fails; the inverse criterion still does that.

By the [prime number theorem in arithmetic progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf), the sum of the lost fractions for tile counts through R is asymptotic to R/(8 log R): about 5R/(8 log R) exceptional prime widths, each losing asymptotically 1/5. This is an arithmetic 1/8 echo of the wedge discussions, not an identification with Collatz. The conditional multiplier density has two accumulation points, 1 and 4/5. This is a full-period wheel count, not a first-survivor estimate or a claim about actual prime tapes.

## Replay

The geometry does not require primality; the following checks include composite moduli, using shifts rather than inversion there. It checks 922,425 nonzero shifts.

```js
const mod=(x,p)=>(x%p+p)%p;
function tail(r,d,j){
 if(j>r)return 0;
 const v=Math.max(0,d-5*(j-1));
 return v+(r-j)*Math.min(5,v);
}
let checks=0;
for(let r=1;r<=35;r++)for(let c=0;c<=2;c++)for(let d=1;d<=70;d++){
 const n=5*r+c,p=n+d,T=Array(r+1).fill(0);
 let E=Array.from({length:r},(_,j)=>5*j+2);
 for(let t=1;t<p;t++){const h=E.filter(i=>mod(i+t,p)>=n).length;T[h]++}
 if(T[0]!==p-1-tail(r,d,1))throw Error("zero");
 for(let j=1;j<=r;j++)if(T[j]!==tail(r,d,j)-tail(r,d,j+1))throw Error(JSON.stringify({r,c,d,j,T}));
 checks+=p-1;
}
console.log(checks);
```
