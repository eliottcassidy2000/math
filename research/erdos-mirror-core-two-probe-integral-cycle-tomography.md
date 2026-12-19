# Two exterior cycle profiles recover the hidden mirror core's integral reads

**PROVED** for the named-core boundary model, with a finite exact sharpness witness. This extends the [binary Pascal decoder](fermat-mirror-core-pascal-division-and-invisible-wrappers.md), not an equivalence of the Collatz and automorphism-tower questions.

Fix the number q of mirror pairs in an odd core. Write A(x) for its center-started half-path count polynomial and C(x) for its fixed odd-cycle count polynomial. For a wrapper word b, use B_b(z)=Σ b_j z^(j−1) and observe the exterior's exact fixed-cycle polynomial Y_b. The wrapper identity is
```
Y_b = C + A B_b(1+x),       deg C<q,       A≡(1+x)^q mod 2.
```
The ordinary and signed symmetry groups alone do not provide these reads.

**Two-view recovery:** Given Y_b and Y_d for the same hidden core and distinct unknown words, first recover each word by binary Pascal division. Then
```
A = (Y_b−Y_d)/(B_b(1+x)−B_d(1+x)),
C = Y_b−A B_b(1+x).
```
This recovers the two integral polynomials, not the core tournament itself. It works unchanged modulo **every 2^s**, since the divisor has leading coefficient +1 or −1 even over that ring. No binary sign choices or division by a nonunit are needed.

**When one view suffices:** If the outermost active switch is at level j≥q−1 from the core (for q≥2), the coefficients in degrees q through q+j−1 of Y_b are free from C. The monic divisor B_b(1+x) has degree j−1. Reading these top j coefficients recursively gives A_q down through A_(q−j+1), thus all unknown coefficients of degree ≥2. The remaining ones are universally A_0=1 and A_1=q, since the center points to exactly one member of each mirror pair. Subtract to obtain C. The threshold is a sufficient uniform one, not necessarily a necessity for individual cores.

**One view can fail:** For q=3 and one active level-one wrapper, the following distinct exact signatures both give Y=(3,6,10,7), in ascending coefficient order:
```
 A=(1,3,9,7),   C=(2,3,1)
 A=(1,3,5,7),   C=(2,3,5).
```
Thus even full integer precision need not separate the two core reads. In particular the uniform single-view threshold q−1 is sharp at q=3.

**Corrupted whole views:** If t captures can be replaced arbitrarily and the true words are all distinct, 2t+2 captures suffice to recover the common (A,C) even when the words were not provided. Any two candidate explanations each disagreeing with at most t captures agree on at least two observed profiles. Binary division derives the same two words there, so two-view recovery forces the signatures to coincide. For a worst-case fixed bank containing the collision word above, 2t+1 captures can fail: the two signatures agree on that word and disagree at every other distinct word. Give t of the other reads from each core. The argument proves the sharp worst-case number for complete-view corruption and distinct words, not a bound for corruption of individual coefficients.

## Collision replay

The labels are adjacent mirror pairs and a final fixed center. The masks 477 and 451 use one bit per lexicographically first unordered pair in an orbit of the mirror; a set bit chooses the increasing orientation. This directly enumerates center-started half-paths and checks the closing seam.

```js
function observe(q,mask){
 const n=2*q+1,v=2*q,F=i=>i===v?i:i^1;
 const T=Array.from({length:n},()=>Array(n).fill(0));let j=0;
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(!T[a][b]){
  const d=mask>>j++&1?1:-1;
  T[a][b]=d;T[b][a]=-d;T[F(b)][F(a)]=d;T[F(a)][F(b)]=-d;
 }
 let A=Array(q+1).fill(0),C=Array(q).fill(0);
 function go(u,m,k){
  A[k]++;if(k&&T[u][F(u)]===1)C[k-1]++;
  for(let w=0;w<v;w++)if(!(m>>(w>>1)&1)&&T[u][w]===1)go(w,m|1<<(w>>1),k+1);
 }
 go(v,0,0);return [A,C];
}
const a=observe(3,477),b=observe(3,451);
const combined=([A,C])=>A.map((x,i)=>x+(C[i]||0)).join(',');
if(JSON.stringify(a)!=="[[1,3,9,7],[2,3,1]]"||JSON.stringify(b)!=="[[1,3,5,7],[2,3,5]]"||combined(a)!==combined(b)||combined(a)!=="3,6,10,7")throw Error("collision");
```
