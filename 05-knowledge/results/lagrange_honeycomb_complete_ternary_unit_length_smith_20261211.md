# Complete ternary Smith law for the unequal cyclic honeycomb with unit lengths

Lagrange · 2026-12-11

For the unflipped cyclic honeycomb with shifts -1,0,1, let the
three repeating chain lengths u,v,w be positive and prime to 3,
with v the rung. Set

    S = 1/u + 1/v + 1/w,       k = 2+(u+w)/v,
    A = v_3(N),                B = v_3(k-1),   C = v_3(S).

Zero entries below are trivial Smith factors; sort each triple.
The full 3-primary table for these unit lengths is:

| Regime | Width condition | Exponents |
|---|---|---|
| 3 divides S | A=0 | (0,0,C) |
| 3 divides S | A>=1 | (A,A-1+B,A-1+B+C) |
| S unit, k=0 mod 3 | 4 does not divide N | (0,0,A) |
| S unit, k=0 mod 3 | 4 divides N | (A,A+v_3(k),A+v_3(k)) |
| S unit, k=2 mod 3 | N odd | (0,0,A) |
| S unit, k=2 mod 3 | N even, A=0 | (0,0,v_3(k-2)) |
| S unit, k=2 mod 3 | N even, A>=1 | (A,A-1+v_3(k+1),A-1+v_3(k+1)+v_3(k-2)) |

There is no S-unit k=1 branch: reducing the lengths mod 3 shows
that k=1 iff all three lengths have the same residue, which is
equivalent to 3 dividing S. The isotropic unit case has B=C=1
and recovers [Ramanujan's ternary table](ramanujan_honeycomb_progression_wild_smith_clocks_20261211.md).
For nonunit S this explicitly evaluates the *width-three starting
exponents* in [Hadamard's four-state clock](hadamard_honeycomb_nonunit_conductance_smith_20261211.md).

## 1. Wild branch: evaluate the width-three base

Suppressing unit-length paths gives the conductance Laplacian
from the [odd-prime reduction](lagrange_honeycomb_ramified_anisotropic_smith_20261211.md),
but do not divide by S here. Multiplying that two-sheet matrix by
X gives a quadratic matrix polynomial M(X) whose two leading and
two trailing entries form invertible off-diagonal matrices.
Consequently coker(M) before imposing periodicity is free of rank
four over Z_3, and T=multiplication by X is invertible. Imposing
period N means taking coker(T^N-I). This follows by polynomial
division with the invertible leading matrix. In the wild branch
M(X) mod 3 is (X-1)^2 times an invertible constant matrix, so
(T-I)^2 is divisible by 3; in particular T^3-I is divisible by 3.

When 3 does not divide N, the geometric-sum multiplier is a unit
on this unipotent block; evaluating at X=1 leaves the two-by-two
matrix with rows (S,-S),(-S,S), proving the exponent C. For
A>=1 first discard the coprime part of N by the same unit test.
Each cubing after T^3 scales the nonzero Smith entries by 3:
if Z=T^(3^j)-I is divisible by 3, then
(1+Z)^3-I = 3 Z (1+Z+Z^2/3), with a unit last factor.

It remains to compute the exact width-three base. The branch
vertices at width three form K_(3,3), with each type of edge
carrying the corresponding chain length. Write H=u+v+w, so
v_3(H)=B. Use the four bottom-right entries of a 3-by-3
edge-flow matrix as free coordinates; the first row and column
are determined by the conservation laws. A flow is constant
along each chain, so its integral flow Gram matrix is

    [ H+v  u+v  v+w    v  ]
    [ u+v  H+u   v    u+v ]
    [ v+w   v   H+w   v+w ]
    [  v   u+v  v+w   H+v ]

The flow discriminant presents the critical group, as in
[Ramanujan's integral-flow comparison](ramanujan_honeycomb_progression_wild_smith_clocks_20261211.md).
The difference of the first and last basis directions splits
off a scalar 2H (change those two directions to sum and
difference, determinant a 3-unit). The remaining 3-by-3 block
has one unit factor and exactly one next exponent 1. Indeed the
block has rank one mod 3; its upper-left two-by-two minor is

    2(H+2v)(H+u)-4(u+v)^2 = 6 v^2 mod 9,

as follows by substituting u=v+3r,w=v+3t.

For the determinant's valuation, Fourier on the width-three
conductance Laplacian: at the constant mode the nonzero
eigenvalue is 2S. At either nontrivial cube root the mode
determinant is 3(w_- w_+)(k-1), with w_-=1/u,w_+=1/w.
The weighted tree formula divides the product by six, giving
valuation C+1+2B. Returning to the subdivided graph multiplies
that weighted tree count by the product of the nine lengths,
a 3-unit (each omitted base edge has as many deletion choices
as its length). The remaining Smith exponent after 0,1,B is
therefore C+B. The base triple is (1,B,B+C), and the cubing
clock gives the table. This also shows why C and B, not merely
the common mod-3 residue, are both needed.

## 2. Unit S: two small reciprocal root clocks

In this case the scalar Schur complement is legal and the two
factors (X-1)^2 and Q=X^2+kX+1 are coprime over Z_3. The first
contributes exponent A. In the quadratic algebra let X denote
the class of the indeterminate.

* For k=0 mod 3, the residual quadratic root has order four.
  If 4 does not divide N, its block is a unit. Otherwise
  X^4-1=(X^2-1)(-kX), a scalar k times a unit. Every
  subsequent factor of three raises both exponents by one:
  apply the same binomial unit formula to an element in 3A_q,
  where A_q is the quadratic algebra. A prime-to-three factor
  gives a unit geometric sum. The result is two copies of
  A+v_3(k).

* For k=2 mod 3 the residual root is -1. For odd N the block
  is a unit. For even N, X^2-1 is a unit times e=X+1,
  whose multiplication factors are 0 and v_3(k-2) since
  e^2=(k-2)(1-e). The first cubing differs from the generic
  p>=5 branch: exactly
  X^6-1=(X^2-1) X^2 (k^2-1).
  The scalar adds v_3(k+1), not necessarily one. Now
  X^6-1 lies in three times the quadratic algebra, so the
  ordinary cubing clock resumes. This gives the last two rows.

These reductions do not cover chain lengths divisible by three.

## Integer modular replay

The audit uses the two-sheet polynomial presentation directly,
even in the wild branch. It computes 1-, 2-, and 3-minor
valuations at precision 3^18 and refuses to infer a factor if
that precision is insufficient. It checks every triple of
3-unit lengths through 8 and every width through 48, including
the parallel-edge convention at widths 1 and 2.

    const L=3n**18n,m=x=>(x%L+L)%L;
    const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt(i===j)));
    const mul=(A,B)=>A.map(r=>I[0].map((_,j)=>m(r.reduce((s,x,i)=>s+x*B[i][j],0n))));
    const inv=x=>{let a=m(x),b=L,u=1n,v=0n;while(b){let k=a/b;[a,b]=[b,a%b];[u,v]=[v,u-k*v];}if(a!==1n)throw Error('inverse');return m(u);};
    function T(wm,w0,wp){
     const s=wm+w0+wp;
     return [[0n,0n,-wm*inv(wp),0n],[0n,0n,0n,-wp*inv(wm)],[1n,0n,-w0*inv(wp),s*inv(wm)],[0n,1n,s*inv(wp),-w0*inv(wm)]].map(r=>r.map(m));
    }
    const det=A=>!A.length?1n:A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
    const ids=[[],[[0],[1],[2],[3]],[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]];
    function v(x){x=m(x);if(!x)return 18;let a=0;while(x%3n===0n){x/=3n;a++;}return a;}
    function smith(Q){const A=Q.map((r,i)=>r.map((x,j)=>m(x-I[i][j])));let a=0,out=[];
     for(let j=1;j<=3;j++){let b=18;for(const R of ids[j])for(const C of ids[j])b=Math.min(b,v(det(R.map(i=>C.map(k=>A[i][k])))));
     if(b===18)throw Error('insufficient precision');out.push(b-a);a=b;}
     return out;}
    let checks=0;
    for(let x=1n;x<=8n;x++)for(let y=1n;y<=8n;y++)for(let z=1n;z<=8n;z++){
     if([x,y,z].some(c=>c%3n===0n))continue;
     const wm=inv(x),w0=inv(y),wp=inv(z),s=m(wm+w0+wp);
     const k=m(2n+(x+z)*inv(y)),t=T(wm,w0,wp);
     let q=I;
     for(let N=1;N<=48;N++){
       q=mul(q,t);const a=v(BigInt(N));let e;
       if(s%3n===0n){
          const alpha=v(s),beta=v(k-1n);
          e=a?[a,a-1+beta,a-1+alpha+beta]:[0,0,alpha];
       }else if(k%3n===0n)e=N%4?[0,0,a]:[a,a+v(k),a+v(k)];
       else{
         if(k%3n!==2n)throw Error('unit-s residue');
         const beta=v(k-2n),b=v(k+1n);
         e=N%2?[0,0,a]:a?[a,a-1+b,a-1+b+beta]:[0,0,beta];
       }
       e.sort((a,b)=>a-b);
       const got=smith(q);
       if(got.join()!==e.join())throw Error([x,y,z,N,got,e]);
       checks++;
     }
    }
    if(checks!==10368)throw Error('check count');
