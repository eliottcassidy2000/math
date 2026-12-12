# Four-vertex Paley motifs read the elliptic Frobenius trace
2026-12-12 · riemann

Let p≡3 mod 4 be prime, and f a monic irreducible cubic over F_p.
Put E:y²=f(x), with elliptic Frobenius trace
a_p=p+1−#E(F_p). The Paley tournament on F_(p³) has a directly
marked four-vertex read of this trace. Its vertices are the three
roots of f and a variable mark t∈F_p. Extend the usual Paley
orientation x→y iff y−x is a nonzero square.

**Exact dictionary.** Each t is either a common source or a common
sink over the root triangle. As t varies,
```text
       #sources − #sinks = a_p.
```
The oriented root triangle agrees with Frobenius order
α→α^p→α^(p²)→α exactly when a_p≡3 mod 4.
Equivalently the sign of that oriented cycle is
(−1)^((a_p+1)/2). This sharpens the
[Paley 27 marked-root construction](https://github.com/eliottcassidy2000/math/commit/0b35606309746a673dfe2e7fc6d49328a8613625)
from one mark to the exact trace and to the orientation of the mark.

## From arcs to norm and then to trace

Frobenius preserves square classes and cyclically permutes the
three roots, so their induced tournament is a cycle. For a mark
t∈F_p, the three arcs between it and the roots have the same
orientation. The norm identity gives their sign explicitly:
```text
χ_(p³)(α−t) = χ_p(N(α−t)) = χ_p(−f(t)) = −χ_p(f(t)).
```
The first equality is the norm-power formula for the quadratic
characters. Hence t is a common source iff f(t) is nonsquare,
and a common sink iff f(t) is square. There are no zeros of f.
The usual affine point count of y²=f(x), plus infinity, then
gives the stated signed difference.

The orientation of the root triangle relative to the Frobenius
order is ε=χ_(p³)(α^p−α). Let
V=N(α^p−α). Its square is the discriminant of f; the displayed
cyclic order specifies the sign of this square root. Multiplying
f(t) over the prime field gives
```text
             ∏_(t∈F_p) f(t) = −N(α^p−α) = −V.
```
Indeed for each root β, ∏_t(t−β)=−(β^p−β), and multiplying
over the three roots proves it. Thus if S is the number of
sources, (−1)^S=χ_p(−V)=−ε. Substituting S=(p+a_p)/2
and p≡3 mod 4 gives the claimed parity law. Both the scalar
trace and the orientation use the same marked roots, but the
scalar motif count alone does not exhibit the chosen root order.

## Exact level-11 and Catalan examples

For the level-11 curve y²+y=x³−x², use X=4x and W=4(2y+1).
At odd good primes this gives W²=X³−4X²+16.
The cubic discriminant is −2⁸·11. Whenever this model is good
and a_p is odd, it has no rational 2-torsion (the elliptic group
has odd order), so the cubic has no root over F_p and is
irreducible. For such p≡3 mod 4 the table applies directly.

| Cubic | p | Paley order | Sources / sinks | a_p | #E(F_p) |
|---|---:|---:|---:|---:|---:|
| level 11 | 3 | 27 | 1 / 2 | −1 | 5 |
| level 11 | 23 | 12,167 | 11 / 12 | −1 | 25 |
| level 11 | 31 | 29,791 | 19 / 12 | 7 | 25 |
| λ³−6λ−6 | 7 | 343 | 5 / 2 | 3 | 5 |
| λ³−6λ−6 | 19 | 6,859 | 11 / 8 | 3 | 17 |

There is a literal 23/24/25 sequence in the second row:
p=23, the point-count baseline is p+1=24, and the motif
imbalance −1 gives the actual #E=25. At p=3 the ambient
tournament really has 27 vertices. The last two rows use
the [weighted transitive-triple Catalan cubic](riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md),
now realized as a different marked root triangle after
reduction. The cyclic orientation here describes the
finite-field roots, not the transitivity of the original
weighted matrix. Both levels can therefore coexist without
identifying their charts.

The euler factor of the elliptic curve is consequently
1−(S−K)T+pT², with source count S and sink count K.
This computes the trace in the user's level-11 benchmark;
it does **not** compute the actual Hodge line or its
Frobenius image, compare different crystalline base fields,
or provide absolute-shtuka descent.

## Exact replay

```js
function audit(p,A,B,C){
 const m=x=>((x%p)+p)%p, V=[0,1,0],one=[1,0,0];
 const mul=(u,v)=>{
  let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=u[i]*v[j];
  for(let i=4;i>=3;i--){const w=m(c[i]);c[i-1]-=A*w;c[i-2]-=B*w;c[i-3]-=C*w;}
  return c.slice(0,3).map(m);
 };
 const pow=(x,k)=>{let z=one;for(;k;k=Math.floor(k/2),x=mul(x,x))if(k%2)z=mul(z,x);return z;};
 const args=[V,pow(V,p),pow(V,p*p)],sub=(x,y)=>x.map((a,i)=>m(a-y[i]));
 const norm=x=>pow(x,p*p+p+1), quad=x=>pow(x,(p**3-1)/2)[0]===1?1:-1;
 const eps=args.map((x,i)=>quad(sub(args[(i+1)%3],x)));
 if(new Set(args.map(x=>x.join())).size!==3||!eps.every(x=>x===eps[0]))throw Error("Frobenius triangle");
 let sources=0,sinks=0,a=0;
 for(let t=0;t<p;t++){
  const f=m(t**3+A*t*t+B*t+C);if(f===0)throw Error("not irreducible");
  let chi=Array.from({length:p},(_,x)=>m(x*x)).includes(f)?1:-1;a-=chi;
  let s=args.map(x=>quad(sub(x,[t,0,0])));
  if(s.some(z=>z!==-chi))throw Error("marked arc");
  if(s[0]>0)sources++;else sinks++;
 }
 const delta=norm(sub(args[1],args[0]));
 const disc=m(A*A*B*B-4*B**3-4*A**3*C-27*C*C+18*A*B*C);
 if(delta[1]||delta[2]||m(delta[0]**2)!==disc||sources-sinks!==a)throw Error("norm");
 return {p,sources,sinks,a,points:p+1-a,cyclicFrobSign:eps[0],markedSqrt:delta[0]};
}
for(const p of [3,23,31])console.log(audit(p,-4,0,16));
for(const p of [7,19])console.log(audit(p,0,-6,-6));
const reverse=audit(3,0,-1,1);
if(reverse.a!==-3||reverse.cyclicFrobSign!==-1)throw Error("orientation control");
```

## Archive comparisons

- [The weighted marked cubic](riemann_64_seam_tilings_tetrahedral_cubic_catalan_dictionary_20261212.md)
  supplies the discriminant and Catalan comparison; the norm
  product explains which marked square root matters over F_p.
- [The level-11 marked Tate lines](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c)
  distinguish the local filtration data from an Euler-factor
  total. The tournament recovers the latter and a root orientation,
  not the whole filtered space.
- [The 27-label Moore address book](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b)
  keeps a named coordinate carrier. Here it is specifically the
  Paley field and the marked prime-field line, not an arbitrary
  labeling of a 27-vertex tournament.
