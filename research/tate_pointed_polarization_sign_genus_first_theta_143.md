# A named shortest theta cycle still leaves a sign genus: first determinant 143

[Cauchy's determinant-23 unmarked theta collision](https://github.com/eliottcassidy2000/math/commit/82debb16fda4451d3706f4f1e490df133dca1a71) · [Atlas: polarization genus and theta cycles](https://github.com/eliottcassidy2000/abstract-structures/commit/8bc3d74cef031dbf2e0c09a83fdc156aae85a7fc) · [Foster–Rabinoff–Shokrieh–Soto: non-Archimedean theta functions](https://arxiv.org/abs/1705.08212).

When a primitive corank-one sublattice has its entire basis marked, the local-to-integral obstruction for a positive definite integral Gram matrix is exactly independent signs on the prime-primary components of one discriminant-group element. A compatible orientation on the one remaining quotient line removes it. But in rank two even a marked shortest cycle does not by itself suffice: the first collision with equal named shortest length has determinant 143, realized by two theta graphs.

## Corank-one criterion

Extend the marked basis to a basis of the whole lattice and write
```
M = [[A,b],[b^T,c]],    D=det M,    G=Z^(g-1)/A Z^(g-1).
```
For a comparison with another such lattice fixing the named vectors, A is fixed. If the lattices compare integrally at every prime, positivity and the valuations of the determinants fix D as an integer. At equal D over Z or Z_l any comparison has shape [[I,t],[0,epsilon]] with epsilon²=1, so epsilon is +1 or −1. Its cross-column changes to A t+epsilon b. This equation on cross-columns also suffices: once the upper block, cross-column and determinant match, the last entry is forced by Schur complementation.

Thus integral isometry fixing the named vectors means [b']=[b] or −[b] in G. Local isometry at all primes means exactly [b']_l=epsilon_l[b]_l in each primary part separately. With a compatible orientation fixing epsilon=+1 at every prime, the local conditions imply the integral one. Without that orientation let t be the number of primes where 2[b]_l≠0. The marked genus contains 2^max(0,t−1) marked integral classes. Indeed the local sign orbit has 2^t cross-column classes, and integral equivalence quotients by simultaneous sign. Every sign combination is realized: choose an integral representative b' by CRT and set c'=D/det(A)+b'^T A⁻¹ b'. This entry is integral at every prime because b' agrees there with a transformed cross-column of the original integral form; it is positive definite by the fixed positive Schur complement.

## The first named-shortest collision

Take
```
M1 = [[12,1],[1,12]],     M2 = [[12,5],[5,14]].
```
Both positive forms have determinant 143, and e1 is a shortest vector of length 12 in both. They come from theta lengths (11,11,1) and (7,9,5) in the shared-edge convention. Here G=Z/12: the cross-terms 1 and 5 agree mod 4 and are opposites mod 3, but are neither equal nor opposite mod 12. At primes other than 3 an explicit marked isometry has t=1/3 and epsilon=1; at 3 use t=1/2 and epsilon=−1. These are integral at the stated primes. The forms are not isometric even after forgetting the mark: they have respectively four and two vectors of squared length 12. Indeed when |y|≥2 the lower bound (143/12)y² exceeds 12; direct minimization over x at y=±1 and y=0 gives the counts.

Minimality holds among all positive binary forms with a marked primitive shortest vector, not just theta forms. Name its squared length a, choose a complement, and reduce the cross-term by changing sign and adding multiples of the marked vector so that 0≤b≤a/2. The complementary squared length c is at least a. Therefore D=ac−b²≥3a²/4. A sign collision requires two primary components of Z/a where sign is nontrivial. This first becomes possible at a=12: it needs two distinct odd primes or one odd prime and a factor of four. For a≥14 the bound gives D≥147, and a=13 has only one primary component. When a=12 the only distinct locally sign-equivalent pair in [0,6] is (1,5), by reduction mod 4 and 3. The form with cross-term 1 then forces D≥12²−1=143, and the displayed pair attains it.

## Tate interpretation

Use the pure uniformizer period matrices pi^(Mij) from the determinant-23 construction. Each local marked isometry U gives the paired tower isomorphism with blocks U^T and U⁻¹, preserving the chosen vector on the quotient period module. The example has the same full coefficient towers even with that named shortest quotient vector; an integral polarized comparison cannot exist. Thus the common orientation on the remaining quotient direction restores the integral length matrix in the marked corank-one model, while merely storing one shortest cycle does not. This is a split totally degenerate local construction, not a height bound.

Exact replay: 843 reduced forms through determinant 143.
```js
let checked=0, hits=[];
const mod=(x,n)=>((x%n)+n)%n;
const primary=n=>{const ans=[];for(let p=2;p<=n;p++){if(n%p)continue;let q=1;while(n%p===0){n/=p;q*=p;}ans.push(q);}return ans;};
for(let a=1;3*a*a<=4*143;a++)for(let b=0;2*b<=a;b++)for(let c=a;a*c-b*b<=143;c++){
 const D=a*c-b*b;checked++;
 for(let d=b+1;2*d<=a;d++){
  if((D+d*d)%a)continue;
  const e=(D+d*d)/a;
  if(e<a||!primary(a).every(q=>mod(d-b,q)===0||mod(d+b,q)===0))continue;
  hits.push([D,a,b,c,d,e]);
 }
}
if(JSON.stringify(hits)!=='[[143,12,1,12,5,14]]')throw Error(JSON.stringify(hits));
for(const [t,e,den] of [[1,1,3],[1,-1,2]]){
 const b=12*t+e*den,c=12*t*t+2*t*e*den+12*den*den;
 if(b!==5*den||c!==14*den*den)throw Error('local transform');
}
const shortest=[1,5].map((b,i)=>{const c=[12,14][i];let k=0;for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)
 if(12*x*x+2*b*x*y+c*y*y===12)k++;return k;});
if(shortest.join(',')!=='4,2')throw Error('minimum');
console.log(checked,hits,shortest);
```
