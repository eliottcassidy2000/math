# Two geometric triangle readouts and a Beanstalk last-join bound

These are extensions of the explicit methods, not re-verifications of the preprints' principal theorems.

## The 24-point design gives a rigid chiral tournament

Use the improved snub cube of [Hardin–Sloane](https://arxiv.org/abs/math/0207211): the proper signed-permutation orbit of coordinates whose squares are the three roots of x³−x²+x/5−1/105. The even rotational moments through degree seven reduce to symmetric polynomials of the squared coordinates of degree at most three; their generators have the spherical means 1, 1/5, 1/105. The possible odd terms give xyz times an alternating polynomial in the squares of degree at most two, necessarily zero. The [AIRR minimality paper](https://airr.science/papers/ARR-2026-6MTXX8RVF581WV7R) instead addresses the lower bound via a rank-20 projection and determinant constraints. That lower bound is not used here.

At a pole u, direct v→w iff det(u,v,w)>0. All 23-vertex tournaments obtained this way are isomorphic by rotation. There are 501 directed triangles and the outdegree multiset is five 10s, thirteen 11s, five 12s. Yet the tournament has trivial automorphisms and is not self-converse. Two rounds of directed color refinement split all vertices and distinguish the converse. This is an explicit check of naming, analogous to the refinement used by [Ye on independently sampled graphs](https://xuda-ye-math.github.io/Graph-Linear/Paper/main.pdf); that paper's running-time result does not transfer.

Exact integer replay:
```js
const M=10n**6n,a=[266635n,422519n,866247n];
const P=[[0,1,2],[1,2,0],[2,0,1],[0,2,1],[2,1,0],[1,0,2]];
const f=t=>105n*t**6n-105n*t**4n*M**2n+21n*t**2n*M**4n-M**6n;
if(!a.every(x=>f(x-1n)*f(x+1n)<0n))throw Error('brackets');
const A=[];
P.forEach((p,h)=>{for(let k=0;k<8;k++){
 const s=[1,2,4].map(j=>k&j?-1n:1n);
 if((s[0]*s[1]*s[2]===1n)===(h<3))A.push(p.map((j,i)=>s[i]*a[j]));
}});
const det=(x,y,z)=>P.reduce((v,p,h)=>v+(h<3?1n:-1n)*x[p[0]]*y[p[1]]*z[p[2]],0n);
const abs=x=>x<0n?-x:x;
for(let i=1;i<24;i++)for(let j=i+1;j<24;j++)
 if(abs(det(A[0],A[i],A[j]))<=18n*10n**12n)throw Error('sign margin');
const E=A.slice(1).map((v,i)=>A.slice(1).map((w,j)=>i!==j&&det(A[0],v,w)>0n));
const rev=E.map((_,i)=>E.map(row=>row[i]));
const colors=M=>{
 let c=M.map(row=>String(row.filter(Boolean).length));
 for(let k=0;k<2;k++)c=M.map((row,i)=>JSON.stringify([c[i],
 row.flatMap((z,j)=>z?[c[j]]:[]).sort(),
 row.flatMap((z,j)=>i!==j&&!z?[c[j]]:[]).sort()]));
 return c.sort();
};
const C=colors(E),D=colors(rev);
if(new Set(C).size!==23||new Set(D).size!==23||JSON.stringify(C)===JSON.stringify(D))
 throw Error('color refinement');
let n=0;
for(let i=0;i<23;i++)for(let j=i+1;j<23;j++)for(let k=j+1;k<23;k++)
 if(E[i][j]===E[j][k]&&E[i][j]===E[k][i])n++;
if(n!==501)throw Error('triangle count');
```
The bracket test places each coordinate within 10⁻⁶ of its midpoint; telescoping the six determinant monomials gives perturbation ≤18·10⁻⁶. The minimum scaled anchored determinant magnitude in the replay is 27969725392112680 (scale 10¹⁸).

On any spherical 7-design, for three independent uniform points X=det(u,v,w)² has moments E X=2/9, E X²=8/75, E X³=16/245. Integrating first over w gives (1−(u·v)²)^j/(2j+1), which integrates explicitly against uniform u·v on [−1,1]. Reflecting the concrete design keeps all these moments and reverses its tournament. Compare the [Paley torus observer](./riemann-paley7-torus-heawood-riesel-mondrian.md).

## Forty centers, 464 contact triangles

The [cross-polytope paper](https://airr.science/papers/ARR-2026-7EWFZHEYKJ8HXA69) uses the explicit 40-center witness at ℓ1 radius 2. It has 8 axes ±2e_i (A), 24 signed pair vectors (B), and 8 half-vectors with even sign parity (C). Join centers at ℓ1 distance 2. Direct integer counting after doubling gives degree 6,14,12 on A,B,C; the triangle counts by types ABB, BBB, BBC, BCC, CCC are 120,192,96,24,32, totaling 464. The degree classes are intrinsic. A B is determined by its two A neighbors; two A's are antipodal exactly when they have no common B neighbor; and each C is determined by its six signed-pair neighbors. Hence automorphisms are precisely the 192 even-signed coordinate permutations. This counts one explicit contact graph, not an upper bound on arbitrary configurations.

## The last Pythagorean join is bounded by 4M²+1

Let B_n be the closure of {1,…,n} under adjoining integral hypotenuses and a(n)=max B_n. The mod-16 step of [the unrestricted Beanstalk paper](https://hexagonmath.org/pdf/2612.04400v1) gives B_n∩4Z=4B_floor(n/4). Put M=a(floor(n/4)), with a(0)=0. At a last join take the divisible leg y≤4M. The other leg x and hypotenuse c have equal parity. The gap d=c−x is even, 2≤d<y, and c=(y²/d+d)/2 decreases with d there. Hence a(n)≤max(n,4M²+1), improving the coefficient 16. When 4M²+1>n, equality holds iff 4M²−1 is in B_n, since the only extremal last join uses y=4M,d=2. A sweep over even divisors d with y²/d even, in increasing c, finds only n=4 attaining equality above the seed ceiling through n=512. For example a(16)=25, a(64)=125, a(256)=625, a(512)=1250. This does not change the proved asymptotic exponent.
