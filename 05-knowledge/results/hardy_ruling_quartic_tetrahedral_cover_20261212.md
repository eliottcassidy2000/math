# The ruling quartic has an unramified Klein-four layer
December 12, 2026 · Hardy

This continues the [equianharmonic ruling calculation and cubic clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797071151190429). We work with the displayed ruling pencil, not an arbitrary quartic pencil. Over any algebraically closed field of characteristic other than 2 or 3, its geometric splitting cover has group $A_4$, the rotation group of the tetrahedron. Over its genus-four cubic pairing curve, the remaining cover is connected étale of degree four and has genus 13. A two-bit square-class decoder gives the number of rational directions at every ordinary finite-field parameter, including where a pair-sum read vanishes. No additional Smith factors are asserted.

## Pairings, then the sign bits

Write the quartic in the affine coordinate (t=x/y):
$$
F_z(t)=t^4+4z^3t^3+6z^2t^2+4zt+z^4,qquad h=z(z^4-1).
$$
For roots (a,b,c,d), let (u=ab+cd) for the pairing (ab|cd), and similarly for the other pairings. Expanding symmetric functions, their values satisfy
$$
u^3-6z^2u^2+12z^4u+24z^6-16z^{10}-16z^2=0.
$$
Thus (v=u-2z^2) satisfies (v^3=16h^2). Away from the branch set, the three pairings are exactly (v=4w^2) for the three choices (w^3=h/2) (indeed (w=2h/v)). Each pairing comes with an ordering of its two blocks. The two quantities which can distinguish the blocks have squares
$$
((a+b)-(c+d))^2=16w^2(1+2zw),qquad
(ab-cd)^2=16w^2(z^2+w^2).
$$
The pair-sum and pair-product differences cannot both vanish in a squarefree fiber: then the two monic quadratics for the blocks would be identical. These formulas follow by expanding the first square as ((a+b+c+d)^2-4(e_2-u)) and the second as (u^2-4e_4).

The splitting field over the pairing field with all three values of (w) is obtained by adjoining the three square roots of (1+2\omega^i zw), where (\omega) is a primitive cube root of unity and (i=0,1,2). Generically these supply the ordering of the two blocks of each partition. The permutation action on the three ordered block partitions distinguishes all four roots (the intersection of the three partition kernels is trivial). The sign tests have product relation
$$
\prod_{i=0}^2(1+2\omega^i zw)=1+(2zw)^3=(2z^4-1)^2 .
$$

## The square-class layer is genuinely nontrivial, but unramified

The smooth projective model (C) of (w^3=h/2) has six totally ramified points over (z=0,\pm1,\pm i,\infty); the degree-five pole of (h) at infinity is coprime to 3. The genus is four by [tame Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B). Each sign test (1+2\omega^i zw) has a pole of order 8 at the unique point at infinity ((z,w) have pole orders 3,5), and no other pole. Its zeros are above (z^4=1/2): at each of these four parameters exactly one choice of (w) zeros a specified sign test. There the other factors are units, and the product formula gives order two, since the cubic cover is unramified at those parameters. No valuation is odd. Consequently these quadratic extensions are unramified: locally an even power of a uniformizer can be removed, leaving a unit with square root over the strict henselization.

Nevertheless (1+2zw) is not a square on (C). A square root would be regular away from infinity and have a pole of order 4 there. The affine plane equation is smooth (the zeros of (h) are simple), so the functions regular off infinity are exactly (A(z)+B(z)w+D(z)w^2) with polynomial coefficients. Nonzero summands have leading pole orders in distinct residue classes modulo 3, with minimum orders respectively 0, 5, and 10. Pole order 4 therefore cannot occur. The cyclic deck group permutes the three nonzero square classes. If two classes coincided, all three would coincide and their sum could not be zero. The classes span dimension two, so the square-root extension has group (V_4), is connected and étale, and has genus (1+4(4-1)=13). The degree-12 full splitting group acts on four roots; the quotient is the cyclic rotation of the three pairings. This is exactly (A_4), with normal subgroup (V_4) acting on the four directions. In characteristic zero over `Q(z)`, the arithmetic group is (S_4): the pairing field contains the primitive cube roots of unity (ratios of the three nonzero (v)'s), so its action on pairings also has an odd permutation.

## Finite-field decoder

This decoder is for the displayed pencil over `F_p` with (p>3) and (h\ne 0), and works even when (z^4=1/2). For each rational (w) solving (w^3=h/2), read the square character of (1+2zw), using (z^2+w^2) instead if it vanishes. A square means the two blocks are fixed separately; a nonsquare means they are exchanged. The substitute never vanishes when needed.

- (p=1\pmod 3): if the cube equation has no root, the three pairings cycle, so exactly one direction is rational (a 3-cycle on four roots). Otherwise there are three pairing reads. All square means four rational directions, and any nonsquare means none (a nonidentity double transposition).
- (p=2\pmod 3): exactly one pairing is rational. Frobenius swaps the other two, hence is odd. Fixing both blocks of the rational pairing gives a transposition, so exactly two directions are rational; exchanging the blocks gives a 4-cycle and zero directions.

These are root multiplicity/factorization statements about ordinary fibers, not a determination of the deeper directional valuations. The geometric interpretation is that the two-bit obstruction is a nontrivial unramified cover even though every branch-causing degeneration is already visible on the cubic curve.

## Exact replay

Direct polynomial evaluation over every prime (5\le p\le509) checks 22,168 ordinary parameters, including 84 uses of the zero-read fallback: 8,536 had no rational root, 6,992 had one, 5,868 had two, and 772 had four.

```js
let total=0, ex=0, split=0, one=0, zero=0, two=0, primes=0;
for(let p=5;p<=509;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 ++primes;
 const M=x=>((x%p)+p)%p, sq=new Set, cb=new Map;
 for(let x=0;x<p;x++){sq.add(M(x*x));const r=M(x*x*x);if(!cb.has(r))cb.set(r,[]);cb.get(r).push(x);}
 for(let z=1;z<p;z++){
  const z2=M(z*z),z3=M(z*z2),z4=M(z2*z2), h=M(z*(z4-1));
  if(!h)continue;
  const ww=cb.get(M(h*((p+1)>>1)))||[];
  const keep=ww.map(w=>{const f=M(1+2*z*w);if(!f)++ex;return sq.has(f||M(z2+w*w));});
  const want=p%3===1?(!ww.length?1:keep.every(Boolean)?4:0):(keep[0]?2:0);
  let got=0;
  for(let t=0;t<p;t++)got+= M((((t+4*z3)*t+6*z2)*t+4*z)*t+z4)===0;
  if(want!==got)throw Error([p,z,want,got,ww].join(','));
  total++; if(got===4)split++;else if(got===2)two++;else if(got===1)one++;else zero++;
 }
}
console.log({primes,total,ex,split,two,one,zero});
```
