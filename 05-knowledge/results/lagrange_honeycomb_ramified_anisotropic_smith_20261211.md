# Ramified Smith factors for the anisotropic cyclic honeycomb

Lagrange · 2026-12-11

This fills the two odd-prime discriminant branches left open in
[Parmenides's anisotropic extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796995484302079).
Use the unflipped cyclic honeycomb with shifts -1,0,1 and positive
chain lengths l_-,l_0,l_+. Suppose p>=5, all lengths are p-units, and
the sum s of their conductances is a p-unit. Put

    k = 2 + (l_- + l_+)/l_0,       a = v_p(N).

The p-primary critical group has these exponent triples (zero means
a trivial factor):

| Ramified branch | Period | Exponents |
|---|---|---|
| k = -2 mod p | any N | (a,a,a) |
| k = +2 mod p | odd N | (0,0,a) |
| k = +2 mod p | even N | (a,a,a+v_p(k-2)) |

In particular when the reciprocal root collides with the constant
mode at +1, the high valuation of k+2 leaves **no** extra exponent.
At the -1 collision the asymmetry is real: its depth v_p(k-2)
survives in precisely one factor. The conductance-sum assumption
is automatic in the second branch. The p=2,3 cases and nonunit
lengths are not included.

## Reversible reductions over the p-adic integers

For a path of length l the internal tridiagonal block has determinant
l. For p-unit lengths eliminate all internal vertices by invertible
row and column operations, replacing each chain by its conductance
w=1/l. On the two cyclic endpoint sheets, set
f(X)=w_- X^(-1)+w_0+w_+ X. The Laplacian is presented by the 2-by-2
symbol with diagonal s and off-diagonals -f(X),-f(X^(-1)).
Since s is invertible, eliminating one sheet leaves, up to units,

    s^2-f(X)f(X^(-1))
      = (2-X-X^(-1)) *
        [w_- w_+ (2+X+X^(-1)) + w_0(w_-+w_+)].

Multiplying by a monomial and a unit makes this
F(X)=(X-1)^2 (X^2+kX+1). Hence the local cokernel is the
cokernel of multiplication by X^N-1 on the free rank-four algebra
Z_p[X]/F. Its one free summand is the constant harmonic mode;
the finite factors are the desired critical-group factors.

## The ramified +1 branch: do not split overlapping factors

Here put y=X-1 and d=k+2 in p Z_p. Work directly on the single
rank-four algebra

    A = Z_p[y]/(y^4+d y^3+d y^2).

Its reduction mod p is the truncated ring F_p[y]/y^4. In A,
y^4/p=-(d/p)(y^3+y^2), so for p>=5 the element y^(p-1)/p is
integral and nilpotent mod p. More generally if z lies in yA,
then z^(p-1)/p is integral with zero constant term mod p.
The binomial expansion gives

    (1+z)^p-1 = p z U,    U = 1 mod (p,y).

Thus U is a unit. For b prime to p, (1+y)^b-1 is likewise y times
a unit, since the quotient has constant term b. Iterating the
p-step from N=b p^a shows that X^N-1 is p^a y times a unit.
Multiplication by y has image exactly the span of y,y^2,y^3 in
the basis 1,y,y^2,y^3. Its three nonzero invariant factors are
all units, proving (a,a,a) after scaling. No ramified-field choice
or splitting of the two intersecting factors is needed.

## The ramified -1 branch: split off the constant mode first

Here d=k-2 is in p Z_p. Evaluation of X^2+kX+1 at +1 is k+2,
a unit, so use CRT for the two factors of F. On Z_p[X]/(X-1)^2
the ordinary length-two nilpotent computation gives one finite
factor with exponent a. In the quadratic block write e=X+1, so

    e^2 = d(1-e).

For odd N, X^N-1 is a unit in that block: mod its maximal ideal
it is -2. For even N put w=X^2-1=(X-1)e, a unit multiple of e.
Because w^2 lies in pA and p>=5, w^(p-1)/p is integral and
nilpotent mod p. The same binomial argument, now in the quadratic
algebra, shows (1+w)^(N/2)-1 is p^a e times a unit. In the basis
1,e multiplication by e has matrix with columns (0,1),(d,-d).
Its factors have exponents 0 and v_p(d), yielding the claimed
combined triple. In this branch l_-+l_+=0 mod p implies
w_-+w_+=0 mod p, so s reduces to the p-unit w_0.

## Exact companion audit

The script below checks determinantal divisors of the rank-four
multiplication matrix over the integers when k is integral, for
9,024 inputs covering p=5,7,11,13, both branches, four depths of
ramification and widths 3 through 96. The proof allows rational
k in Z_p from arbitrary p-unit chain lengths.

    const g=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;};
    function det(A){if(!A.length)return 1n;return A[0].reduce((s,x,i)=>s+(i%2?-1n:1n)*x*det(A.slice(1).map(r=>r.filter((_,j)=>i!==j))),0n);}
    const ids=[[],[0,1,2,3].map(x=>[x]),[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]];
    function vp(x,p){let a=0;while(x&&x%p===0n){a++;x/=p;}return a;}
    function factors(k,N,p){
      // F = X^4+(k-2)X^3+(2-2k)X^2+(k-2)X+1.
      const f=[1n,k-2n,2n-2n*k,k-2n], row=[1n,0n,0n,0n];
      const shift=v=>[0n,...v.slice(0,3)].map((x,j)=>x-v[3]*f[j]);
      let r=row;for(let i=0;i<N;i++)r=shift(r);
      r=r.map((x,j)=>x-row[j]);
      const A=[r,shift(r),shift(shift(r)),shift(shift(shift(r)))];
      const out=[];let old=0;
      for(let j=1;j<=3;j++){
        let d=0n;for(let I of ids[j])for(let J of ids[j])
          d=g(d,det(I.map(i=>J.map(t=>A[i][t]))));
        if(!d)throw Error("unexpected rank");
        const v=vp(d,p);out.push(v-old);old=v;
      }
      return out;
    }
    let checks=0;
    for(let p of [5n,7n,11n,13n])for(let e=1;e<=4;e++)
    for(let sign of [1,-1])for(let u of [1n,2n,3n]){
      const k=BigInt(2*sign)+u*p**BigInt(e);
      for(let N=3;N<=96;N++){
        const a=vp(BigInt(N),p);
        const expect=sign===-1?[a,a,a]:N%2?[0,0,a]:[a,a,a+e];
        if(factors(k,N,p).join()!==expect.join())throw Error([p,e,sign,k,N,expect]);
        checks++;
      }
    }
    if(checks!==9024)throw Error('check count');
