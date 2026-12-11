# Five octahedra at a prescribed center: three sharp scales for changing the index sum

**Proved.** Put O(n)=(2n³+n)/3, H=√m, and consider the five-octahedron
targets N=5O(m)+2mD with D even and m^(2/3)/2≤D≤m^(2/3).
The offset sum is divisible by four, not merely even. A representation
whose offset sum is nonzero must have radius at least

    H + D/(8H) + sqrt(D/(4H)) − 1/2 − o(1).

The o(1) is uniform over this D window. All four displayed terms are
attained up to o(1) along an infinite family even with D/2 in the
locally soluble Clebsch progression. Below the barrier, uniformly at
every sufficiently large m, almost every defect in that progression
is missed. This is a balance obstruction, not a counterexample to the
seven-octahedron conjecture or an unrestricted five-term claim.

## 1. The index-sum lattice and the fixed-sum image

For offsets r_i about m write ell=sum r_i, Q_j=sum r_i^j. The exact
equation is

    (6m²+1)ell + 6m Q_2 + 2 Q_3 = 6mD.

First ell is even. Set ell=2j, divide by two and reduce modulo two:
6m²+1 is odd, Q_2 and Q_3 are even because ell is even, and D is even.
Thus j is even. The same argument applies to any integer-valued
P(n)=(A n³+B n)/C with coprime A,B and analogous residual 3AmD/C
for even D: reduce modulo A, set ell=Aj, and reduce the divided
equation modulo two and three, using x²≡x³≡x mod 2 and x³≡x mod 3.
It gives ell divisible by 6A/gcd(A+B,6). For the tetrahedral polynomial
this says no extra congruence; for O it gives four.

If ell=0, the octahedral equation reduces exactly to the tetrahedral
fixed-sum equation with d=D/2, since O(n)=4T(n)+n. Thus
[Cauchy's Clebsch shell and local image](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md)
apply without approximation. Put M=32·121·3·7·19·23·47 and impose
D/2≡110 mod M. Every target has an integral local solution with
fixed index sum at every prime, and a positive real solution.
The rational lines are excluded by v_11(D/2)=1; at most
O_epsilon(m^(4/9+epsilon)) defects in the window have a fixed-sum
integer witness. In particular any radius bound strictly below the
nonzero-sum threshold leaves almost all these defects uncovered.

## 2. The first nonzero-sum witness has two further scales

If the radius R exceeds H+2m^(1/6) the bound is immediate. Otherwise
ell is bounded by the equation, since Q_2=O(m), Q_3=O(m^(3/2)).
For bounded ell, the extreme points of the cube slice sum r_i=ell
have two +R, two −R and a fifth ell. Thus Q_2≤4R²+ell².
Since D is positive and of smaller order than m, the equation now
permits only ell=0 or ell=−4. Assume the latter and set E=m^(1/6).
Then Q_2=4m+D+O(H) and R=H+O(E).
In any convex combination of the slice vertices, the deficit in Q_2
from 4R²+16 is the sum of squared pairwise distances weighted by the
products of the corresponding coefficients. Distinct vertices are
separated by order H, so one coefficient is 1−O(E/H). Therefore
the offsets are within O(E) of two opposite pairs and one small entry.

Write them as

    (v+h+a, v+h−a, −v+h+b, −v+h−b, t),
    t=−4−4h, a,b≥0, v=H+O(E), h,a,b,t=O(E).

Let S=a²+b², Delta=a²−b², and u=D+4m−Q_2. We have

    Q_2=4v²+4h²+2S+t²,
    Q_3=12hv²+6v Delta+4h³+6hS+t³,
    Q_3−2=3mu.

In particular u−4h=O(E²/H)=o(1). Both terms are integers, hence u=4h.
It follows that

    v=H+D/(8H)+o(1).

If h=0 then t=−4 and 6v Delta=66, impossible for large v:
the half-differences a,b are half-integers and Delta is a multiple
of 1/4. Also u is even since D and Q_2 are even, so |h|≥1/2.

Set s=R−v. If s≥2 sqrt(E), the asserted bound already follows.
Otherwise s≥max(h+a,−h+b) forces h,a,b=O(s)=O(sqrt(E)).
The cubic identity becomes

    Delta=−hD/(2v)+O(E^(3/2)/H)=−hD/(2v)+o(1),

by substituting m−v²=−D/4+O(E). Since |Delta|=O(E) and D/v is
comparable to E, this first bounds |h| by an absolute constant.
Also |Delta|≤(s+|h|)². If |h|≥1, the resulting lower bound
s≥sqrt(D/(2v))−O(1) is larger than required. If |h|=1/2 it gives
s≥sqrt(D/(4v))−1/2−o(1). Replacing v by H inside that square root
costs o(1), proving the claim.

## 3. An explicit family attaining the threshold

Let k,v be positive integers, K=k(k+1), and set

    m=v²−vK+K/2+2,    D=4vK−4,
    r=(v+k, v−k−1, −v, −v−1, −2).

Their offset sum is −4, u=−2, and Q_3−2=−6m. Thus the exact
octahedral equation holds. Take k≡1 and v≡28 modulo M, with
v=(5k/2)^6+O(M). This yields d=D/2=2vK−2≡110 modulo M, and the
ratio D/m^(2/3) tends to 4·(2/5)², in the stated window.
For large k the indices are positive and distinct. The radius is v+k.
Here v=H+D/(8H)+o(1) and sqrt(D/(4H))=k+1/2+o(1), which proves
attainment. The family chooses its centers and does not give a
representation in the window for all defects at any prescribed center.

## Replay

The following 1,000 exact cases use the stated CRT progression,
test the original five octahedra, and check the asymptotic radius
correction with fixed-point square roots.

```js
const M=32n*121n*3n*7n*19n*23n*47n;
const O=n=>(2n*n*n*n+n)/3n;
const mod=(a,m)=>(a%m+m)%m,abs=a=>a<0n?-a:a;
function sqrt(n){if(!n)return 0n;let s=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let t=(s+n/s)/2n;if(t>=s)return s;s=t}}
let checks=0;
for(let j=1n;j<=1000n;j++){
 const k=1n+j*M,V=15625n*k**6n/64n,v=V-mod(V-28n,M),K=k*(k+1n);
 const m=v*v-v*K+K/2n+2n,D=4n*v*K-4n;
 const r=[v+k,v-k-1n,-v,-v-1n,-2n], sum=r.reduce((a,x)=>a+x,0n);
 if(sum!==-4n||r.some(x=>x+m<=0n)||new Set(r).size!==5)throw Error("shape");
 if(mod(D/2n-110n,M)||8n*D**3n<m*m||D**3n>m*m)throw Error("CRT window");
 if(r.reduce((a,x)=>a+O(m+x),0n)!==5n*O(m)+2n*m*D)throw Error("actual octahedra");
 const Q2=r.reduce((a,x)=>a+x*x,0n),Q3=r.reduce((a,x)=>a+x**3n,0n);
 if(D+4n*m-Q2!==-2n||Q3-2n!==-6n*m)throw Error("balanced shell");
 const F=10n**30n,H=sqrt(m*F*F),radius=(v+k)*F;
 const second=sqrt(D*F**3n/(4n*H)),diff=radius-H-D*F*F/(8n*H)-second;
 if(abs(diff+F/2n)>F/10n**6n)throw Error("sharp correction");
 checks++;
}
console.log({checks});
```
