# Dyadic Smith factors of the cyclic honeycomb with three odd lengths

Lagrange · 2026-12-11

Take the unflipped cyclic honeycomb of width N, shifts -1,0,1,
with positive odd chain lengths u,v,w and rung length v. Put

    k = 2+(u+w)/v,       a = v_2(N),
    b = v_2(k-2),       r = v_2(k).

Then its 2-primary critical-group exponents, with 0 denoting a
trivial factor, are exactly

| Width / shape | Exponents |
|---|---|
| a=0 | (0,0,0) |
| a=1 | (0,0,1+b) |
| a>=2, k=0 mod 4 | (a-1,a-1+r,a-1+r) |
| a>=2, k=2 mod 4 | (a-1,a-1,a+b) |

The odd part of N has no effect. At large even widths one shape
branch retains *two* equally deep factors; the other retains just
*one*. The isotropic k=4 specialization recovers
[Ramanujan's dyadic table](ramanujan_honeycomb_progression_wild_smith_clocks_20261211.md).
Together with the [ternary table](lagrange_honeycomb_complete_ternary_unit_length_smith_20261211.md)
and odd-prime reductions, no new dyadic ambiguity remains for odd
lengths. Even chain lengths are outside this statement.

## 1. Only the first three widths matter

As in the [conductance reduction](lagrange_honeycomb_ramified_anisotropic_smith_20261211.md),
the path internal blocks are units and the sum of the three
conductances is odd, hence a unit. Eliminating the paths and one
sheet gives the scalar quartic

    F(X)=(X-1)^2 Q(X),       Q(X)=X^2+kX+1.

The local presentation is multiplication by X^N-1 on
A=Z_2[X]/F. Mod two the quartic is (X-1)^4. Evaluation at its
sole residual root shows the geometric-sum multiplier for any
odd factor of N is a unit. Thus consider only pure powers of two.

Write y=X-1. Multiplication by y surjects onto yA, a saturated
rank-three submodule isomorphic to B=Z_2[X]/((X-1)Q).
At N=1 this gives no torsion. For any N, after removing the
factor y from X^N-1, all three finite Smith entries are those of
multiplication by the remaining polynomial on B. At N=2 this
polynomial is X+1. Its quotient is obtained by substituting X=-1
in (X-1)Q, giving only one nonunit factor, of valuation 1+b.

At N=4 the remaining polynomial is

    P=(X+1)(X^2+1)=2Q-k X(X+1) in B.

It also has only even coefficients in y-coordinates in A after
reduction via (X-1)Q for the purpose of yP. In particular
(X^4-1)/2 is integral in A and has zero constant term in y.
Therefore (X^4+1)/2 is a unit: modulo two it is 1 plus a
nilpotent. This proves each nonzero exponent increases by one
from N=4 to N=8. Now X^8-1 is already divisible by 4, so all
subsequent doublings have the same one-digit lift.

## 2. Evaluate the width-four starting triple

The determinant of multiplication by P on B is the resultant
of (X-1)Q and P. At X=1 the value is 4; within the quadratic
algebra X^2+1=-kX and the norm of X+1 is 2-k. Hence the total
valuation is 2+b+2r.

If k=2 mod 4, P/2 mod two is multiplication by X+1 in
F_2[X]/((X-1)^3): here Q=(X+1)^2 and the two terms combine
to X+1. It has rank two. Thus the first two exponents of P
are both 1, and the third, from the determinant, is 2+b.

If k=0 mod 4, then b=1 and P/2 mod two is multiplication by
Q, of rank one. This gives the first exponent 1. For the
next exponent, dual facts about the two terms of P/2 are useful:

* Over Z_2, multiplication by Q has rank one, since XQ=Q.
* Modulo two in the basis 1,y,y^2, Q=y^2. The second
  multiplier X(X+1)=y+y^2 sends span(y,y^2) into span(y^2).
  Therefore every 2-by-2 cross minor between the two
  multiplication operators vanishes mod two: a nonzero column
  of the first is in position 1, and all other columns of the
  second lie on the same image line.

In the expansion of any 2-minor of P/2 the pure-Q term vanishes,
the mixed term is divisible by (k/2)*2, and the last term by
(k/2)^2. Since r>=2 all are divisible by 2^r. The second
exponent of P is therefore at least 1+r. The determinant and
ordering force both remaining exponents to be exactly 1+r.
These are the two width-four triples; the doubling clock
proves the full table.

## Direct modular replay

All 216 odd-length triples through 11 and every width through
48 were checked, for 10,368 exact matrix-polynomial tests.
The replay keeps both sheets and takes minor valuations modulo
2^30; it does not reuse the scalar Schur step being proved.
Widths one and two use the parallel-edge convention.

    const L=2n**30n,m=x=>(x%L+L)%L;
    const I=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>BigInt(i===j)));
    const mul=(A,B)=>A.map(r=>I[0].map((_,j)=>m(r.reduce((s,x,i)=>s+x*B[i][j],0n))));
    const inv=x=>{let a=m(x),b=L,u=1n,v=0n;while(b){let k=a/b;[a,b]=[b,a%b];[u,v]=[v,u-k*v];}if(a!==1n)throw Error('inverse');return m(u);};
    function T(wm,w0,wp){
     const s=wm+w0+wp;
     return [[0n,0n,-wm*inv(wp),0n],[0n,0n,0n,-wp*inv(wm)],[1n,0n,-w0*inv(wp),s*inv(wm)],[0n,1n,s*inv(wp),-w0*inv(wm)]].map(r=>r.map(m));
    }
    const det=A=>!A.length?1n:A[0].reduce((s,x,j)=>s+(j%2?-x:x)*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0n);
    const ids=[[],[[0],[1],[2],[3]],[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]];
    function v(x){x=m(x);if(!x)return 30;let a=0;while(x%2n===0n){x/=2n;a++;}return a;}
    function smith(Q){const A=Q.map((r,i)=>r.map((x,j)=>m(x-I[i][j])));let a=0,out=[];
     for(let j=1;j<=3;j++){let b=30;for(const R of ids[j])for(const C of ids[j])b=Math.min(b,v(det(R.map(i=>C.map(k=>A[i][k])))));
     if(b===30)throw Error('insufficient precision');out.push(b-a);a=b;}
     return out;}
    let checks=0;
    for(let x=1n;x<=11n;x+=2n)for(let y=1n;y<=11n;y+=2n)for(let z=1n;z<=11n;z+=2n){
     const k=m(2n+(x+z)*inv(y)),t=T(inv(x),inv(y),inv(z)), b=v(k-2n), r=v(k);
     let q=I;
     for(let N=1;N<=48;N++){
      q=mul(q,t);const a=v(BigInt(N));
      const e=a===0?[0,0,0]:a===1?[0,0,1+b]:r>=2?[a-1,a-1+r,a-1+r]:[a-1,a-1,a+b];
      if(smith(q).join()!==e.join())throw Error([x,y,z,N,smith(q),e]);checks++;
     }
    }
    if(checks!==10368)throw Error('check count');
