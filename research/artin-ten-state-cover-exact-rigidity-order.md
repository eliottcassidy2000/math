# The inherited ten-state clock becomes rigid exactly at order 2m

Use [the three-tone endpoint's ten named addresses](https://github.com/eliottcassidy2000/math/blob/0d0a8728ef915b8a927806a85701c60dca7ecda3/research/riemann-artin-three-tone-endpoint-unique-weights.md) and its m-fold torus cover. Refine the [general translate-of-a-full-base-test bound](https://github.com/eliottcassidy2000/math/blob/8c1c9f2d858827df3af50224e087f3b09a257436/research/artin-cover-lift-sheet-weight-rigidity.md) from 2m+floor(2m/3) to the **sharp order 2m**. At that order all 10m² inherited physical sites and their masses are forced. At order 2m−1 there is instead an exact law on at most **7m²** of the same sites.

## One asymmetric minor fits every translated residue hexagon

Let H_R={max(|x|,|y|,|x−y|)≤R}. Choose residue representatives (u,v) with 0≤u,v<m, then express the tested characters as (u,v)+m(a,b). For **0≤u≤v≤m**, the fixed set
```
(-2,-2), (-2,-1), (-1,-2), (-1,-1), (-1,0),
(0,-2), (0,-1), (0,0), (0,1), (1,-1)
```
lies in H₂−(u/m,v/m). Indeed each coordinate shift lies in [0,1]; the listed coordinates are in [-2,1]. Each difference a−b is in [-1,2], and the additional difference (u−v)/m is in [-1,0]. For u≥v, swap the two coordinates. The set of base sites is invariant under that swap, so this preserves rank. This is why one need not put a whole translated copy of H₂ into each residue: a ten-row asymmetric minor fits where the 19-row hexagon may not.

The determinant of the base evaluation matrix on these ten characters is nonzero (the exact integer certificate below gives modulus >10 with considerable margin). For each residue, the sheet Fourier amplitudes are therefore recovered by the same base minor up to coordinate permutation and a diagonal unit phase, as in the general cover argument. At residue zero the constant row has mass 1 and the other queried rows vanish, forcing the known base weights. At every other residue all ten queried moments vanish. Inverting the finite sheet transform gives the uniform sheet weights above each base address.

For k=2m−1 the only base characters inherited through the zero residue are H₁, with the constant and three conjugate pairs. On the original ten addresses, the exact H₁ moment target is in the convex hull of their six-real-coordinate moment vectors, so Carathéodory uses at most seven. Take that base law and spread each mass uniformly over its m² sheets. The sheet average kills every nonzero residue automatically; the base law kills the nonconstant zero-residue tests. Thus at least three whole base fibers can be omitted below the threshold, without moving a site.

## Exact replay of the asymmetric minor

Use the cited certified coordinate box, with T,a,b within 10^(−12) of the supplied rational centers. The listed exponents have absolute argument <20, and a true exponential entry differs from its fixed-point replay by <10^(−10): the center perturbation contributes at most 12·10^(−12); the degree-200 Taylor tail and rounding are negligible (less than 10^(−20), by the factorial tail and an exp(20) rounding amplification bound). The resulting determinant perturbation is <0.001 by replacing the ten rows one at a time and applying Hadamard, using Euclidean row norm ≤√10(1+10^(−10)) and row error ≤√10·10^(−10). The integer Bareiss replay tests a much larger tolerance than that.

```js

const Q=10n**36n;
const [T,a,b]=[7988830158726785n,3380846624052047n,1300763749756514n].map(x=>x*(Q/10n**15n));
const P=[];for(let z of [[0n,a,T-a],[b,b,T-2n*b],[T/3n,T/3n,T/3n]]){
 const S=new Set();for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){const key=z[i]+","+z[j];if(!S.has(key)){S.add(key);P.push([z[i],z[j]])}}}
const rows=[[-2,-2],[-2,-1],[-1,-2],[-1,-1],[-1,0],[0,-2],[0,-1],[0,0],[0,1],[1,-1]];
function trig(x){let c=0n,s=0n,t=Q;for(let i=0;i<=200;i++){if(i%4===0)c+=t;if(i%4===1)s+=t;if(i%4===2)c-=t;if(i%4===3)s-=t;t=t*x/(Q*BigInt(i+1));}return [c,s]}
const mult=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], sub=([a,b],[c,d])=>[a-c,b-d], abs2=([a,b])=>a*a+b*b;
function div([a,b],[c,d]){let n=c*c+d*d,x=a*c+b*d,y=b*c-a*d;if(!n||x%n||y%n)throw Error("division");return [x/n,y/n];}
let R=rows.map(([i,j])=>P.map(([x,y])=>trig(BigInt(i)*x+BigInt(j)*y))), prev=[1n,0n];
for(let k=0;k<9;k++){let p=R.findIndex((z,i)=>i>=k&&abs2(z[k])>0n);if(p<0)throw Error("pivot");[R[k],R[p]]=[R[p],R[k]];const h=R[k][k];
 for(let i=k+1;i<10;i++)for(let j=k+1;j<10;j++)R[i][j]=div(sub(mult(h,R[i][j]),mult(R[i][k],R[k][j])),prev);
 prev=h;
}
const norm2=abs2(R[9][9]),scale=Q**20n;
if(norm2<=100n*scale)throw Error("determinant");

```

The same fixed minor supplies a uniform inverse constant across sheet modes, so the single-missing-site Ω(m^(−2)) leakage conclusion holds already at order 2m. This concerns only inherited addresses of this finite clock, not new supports, divisor location, or arithmetic descent.

## One order below rigidity: exactly 3m real weight parameters

At order 2m−1 the space of normalized exact weight vectors on the inherited support has real affine dimension **3m**; its positive part has the same dimension. Moreover the only freedoms come from the zero residue and the three open collision lines of the sheet group: u=0, v=0, u=v.

For the residues away from those lines, the same asymmetric minor still fits. If 0<u<v<m, all coordinate shifts are in [1/m,1−1/m] and u−v has distance at least one tick from both ends of [−m,0]. Every one of the ten inequalities at order 2m is therefore inset by at least one tick. Coordinate exchange covers the opposite ordering. The zero residue contains exactly H₁ and has rank seven, which gives three dimensions at zero.

For one collision line take residue (0,v), 0<v<m. The packet is the ten characters with a∈{−1,0,1}, b∈{−2,−1,0,1} and −1≤a−b≤2. Swapping the first and third phase ports sends (a,b) to (−a,b−a) up to a nonzero scalar depending on a and T, since the three phase times sum to T. On the character packet this is an involution with four fixed rows and three exchanged pairs, so its negative eigenspace has dimension three. On the addresses the same involution exchanges four pairs and fixes two addresses, so the positive eigenspace has dimension six. An equivariant evaluation matrix thus has rank at most 6+3=9. The integer nine-row minor below has nonzero determinant, so it has rank exactly nine. The other collision lines are equivalent by permuting the marked triple (0,u,v): re-reference a permuted frequency triple by subtracting its new third coordinate. This leaves the hex span unchanged and changes the evaluation only by nonzero row factors, integer-packet shifts and column permutation.

Hence the sole nonzero-residue kernel amplitudes have dimension one at each of the 3(m−1) collision residues. Conjugate residue pairs turn two complex one-dimensional kernels into two real dimensions; a self-conjugate residue turns one complex line into one real dimension. At zero the three-dimensional real kernel must also preserve the constant row, already part of H₁. The lifted law is strictly positive at every site, so every small real kernel direction is physically feasible. The affine dimension is 3+3(m−1)=3m.

Both smaller minors use the same rational centers, fixed-point arithmetic and perturbation margin as above. The replay checks that their determinants have modulus >10:
```js

const Q=10n**36n;
const [T,a,b]=[7988830158726785n,3380846624052047n,1300763749756514n].map(x=>x*(Q/10n**15n));
const P=[];for(let z of [[0n,a,T-a],[b,b,T-2n*b],[T/3n,T/3n,T/3n]]){
 const S=new Set();for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(i!==j){const key=z[i]+","+z[j];if(!S.has(key)){S.add(key);P.push([z[i],z[j]])}}}
const rows=[[-2,-2],[-2,-1],[-1,-2],[-1,-1],[-1,0],[0,-2],[0,-1],[0,0],[0,1],[1,-1]];
function trig(x){let c=0n,s=0n,t=Q;for(let i=0;i<=200;i++){if(i%4===0)c+=t;if(i%4===1)s+=t;if(i%4===2)c-=t;if(i%4===3)s-=t;t=t*x/(Q*BigInt(i+1));}return [c,s]}
const mult=([a,b],[c,d])=>[a*c-b*d,a*d+b*c], sub=([a,b],[c,d])=>[a-c,b-d], abs2=([a,b])=>a*a+b*b;
function div([a,b],[c,d]){let n=c*c+d*d,x=a*c+b*d,y=b*c-a*d;if(!n||x%n||y%n)throw Error("division");return [x/n,y/n];}

function determinant(R){let prev=[1n,0n],N=R.length;for(let k=0;k<N-1;k++){let p=R.findIndex((z,i)=>i>=k&&abs2(z[k])>0n);if(p<0)return 0n;[R[k],R[p]]=[R[p],R[k]];const h=R[k][k];for(let i=k+1;i<N;i++)for(let j=k+1;j<N;j++)R[i][j]=div(sub(mult(h,R[i][j]),mult(R[i][k],R[k][j])),prev);prev=h;}return abs2(R[N-1][N-1]);}

function check(B,J) {
 const R=B.map(([i,j])=>J.map(t=>trig(BigInt(i)*P[t][0]+BigInt(j)*P[t][1])));
 if(determinant(R)<=100n*Q**BigInt(2*J.length)) throw Error("small minor");
}
check([[-1,-1],[-1,0],[0,-1],[0,0],[0,1],[1,0],[1,1]],[0,3,4,6,7,8,9]);
check([[-1,-2],[-1,-1],[-1,0],[0,-2],[0,-1],[0,0],[0,1],[1,0],[1,1]],
      [0,1,2,3,5,6,7,8,9]);
```
The loss of rigidity is therefore on three named residue seams, not a general freedom to move the phase board.
