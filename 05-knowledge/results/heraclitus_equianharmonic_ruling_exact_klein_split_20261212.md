# The equianharmonic ruling: exact square-class reads after the cubic clock

This extends [Euler's cubic-clock observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797071151190429). Work in the coordinates of the displayed monic ruling quartic
$$
F_z(T)=T^4+4z^3T^3+6z^2T^2+4zT+z^4,qquad h=z(z^4-1).
$$
The statements over finite fields use this coordinate chart over that field; they do not bypass the separate descent needed if a chosen ruling-coordinate transformation is defined only over an extension. Only characteristics other than 2 and 3 are considered.


## New: exact counts at every precision near a degenerate fiber

[Hardy's independent two-bit result](https://github.com/eliottcassidy2000/math/commit/fa15424bc1fbd28a44d3391a989139aac2187cd5) also gives the ordinary-fiber classification. The following addresses a different question: the congruence counts when the fiber *reduces to one of the six axes*, but the parameter is not exactly on it.

Work over Q_p with p>3, z integral, h nonzero and m=v_p(h)>0. Put u=h/p^m and let epsilon be the reduction of 2z^4−1, a unit. For N≥1, the exact number A_N of t modulo p^N with F_z(t)=0 modulo p^N is

* A_N = p^(N−ceil(N/4)) if 3N≤4m;
* A_N = R p^m if 3N>4m, where R=1 if 3 does not divide m, and otherwise R is 1 plus the number of roots of X^3=−4 epsilon u over F_p.

For the axis at infinity use z→1/z and reciprocal coordinates. At an exact axis the translated form is a pure fourth power, so the first formula holds for all N.

To prove the count, write s=t+z^3 and k=m/3. Put n=v_p(−3z^2h^2), which is 4m if z reduces to zero and 2m otherwise. The constant and linear coefficients have valuations n and m; the quadratic has valuation ≥m. There is a unique deep rational root of valuation n−m: substituting s=p^(n−m)S and dividing by p^n gives a linear polynomial with unit slope and nonzero constant modulo p, so this follows by Hensel. Over the field obtained by adjoining p^(1/3), scaling by p^k gives reduction S(S^3+4 epsilon u), with four distinct roots over the residue closure. Consequently every pair of roots of the original polynomial has difference of valuation exactly k. If k is an integer, this same scaling over Q_p and simple Hensel give exactly the stated R rational roots. Otherwise the three shallow roots cannot be rational.

For v_p(s)<k every factor has valuation v_p(s), so v_p(F_z(t))=4v_p(s). For v_p(s)≥k every factor has valuation at least k. This yields the early range. Above 4k, one unique root must have distance valuation >k from s; that root is rational because uniqueness makes it Galois-invariant. All other factors have valuation exactly k, and the congruence is precisely s≡r modulo p^(N−m) for that unique root r. These R balls are disjoint because N−m>k, and each allows p^m residues modulo p^N. This is a local lifting count for the quartic, not a statement of the Smith factors of the deck graph.

The second replay checks all 540 choices of parameter and precision in the listed small ranges by scanning 7,224,012 residues.

```js
function replayAxes(){
 let cases=0, residues=0;
 for(const p of [5,7,11])for(const axis of [0,1,-1])for(let m=1;m<=6;m++)for(const u of [1,2]){
  const z=axis+u*p**m, zz=BigInt(z), h=zz*(zz**4n-1n);
  const c=Number((-4n*(h/(BigInt(p)**BigInt(m)))*(2n*zz**4n-1n))%BigInt(p));
  let R=1;
  if(m%3===0)for(let x=1;x<p;x++)R+=((x*x*x-c)%p===0?1:0);
  for(let N=1;N<=5;N++){
   const q=p**N,z1=z%q,z2=z1*z1%q,z3=z1*z2%q,z4=z2*z2%q;
   let count=0;
   for(let t=0;t<q;t++)if(((((((t+4*z3)*t+6*z2)%q)*t+4*z1)%q)*t+z4)%q===0)count++;
   const expected=3*N<=4*m?p**(N-Math.ceil(N/4)):R*p**m;
   if(count!==expected)throw Error(JSON.stringify({p,axis,m,u,N,count,expected}));
   cases++;residues+=q;
  }
 }
 return {cases,residues};
}
console.log(replayAxes());
```

## Exact rational-direction test, for every nonaxis parameter

Let z be finite with h nonzero in F_p. Form the set W of solutions to w^3=h/2.

* If p≡1 mod 3 and W is empty, there is exactly one rational direction, as in the cubic clock.
* If p≡1 mod 3 and W is nonempty, there are exactly four rational directions iff every **nonzero** member of {1+2zw : w in W} is a square; otherwise there are zero. The three entries have product (2z^4−1)^2. Away from z^4=1/2 just two square tests are needed; on that exceptional locus use the two nonzero entries.
* If p≡2 mod 3, W has one member w. If 1+2zw is nonzero, there are exactly two rational directions iff it is a square, and zero otherwise. If it is zero, replace the tested entry by **3**. In particular on p≡11 mod 12 that exceptional case always has two rational directions.

Here and below “square” permits 0 only when 0 is explicitly ignored. All directions are simple in these fibers, so over Q_p each rational residue direction for a lift of z has exactly one p-adic lift.

## Proof of the reads

For general monic quartic T^4+bT^3+cT^2+dT+e, the three pairing values U are r_i r_j+r_k r_l. Their polynomial is
$$
U^3-cU^2+(bd-4e)U+4ce-b^2e-d^2,
$$
by expansion in the roots. After U=u+c/3 our polynomial is u^3=16h^2, and w in W corresponds bijectively to u=4w^2 when the pairings are defined: the inverse is w=2h/u. These are the usual pairing resolvent and invariant conventions (see [Cremona–Fisher, *On the equivalence of binary quartics*](https://johncremona.github.io/papers/quartequiv.pdf)).

In a fixed pairing, write s_1,s_2 for the sums of the roots in the two blocks. Since s_1+s_2=−b and s_1s_2=c−U, we get
$$
(s_1-s_2)^2=b^2-4c+4U
=16(z^6-z^2+w^2)=16w^2(1+2zw).
$$
The products of the roots within the blocks have difference with square U^2−4e. When the sums coincide, w=−1/(2z), z^4=1/2, and U=4z^2, so this second square is 12z^4. The blocks are distinguished by their products at that point. Their interchange is read by the character of 3.

In the cube case with p≡1 mod 3 all pairings are fixed. Over an algebraic closure label the roots 1 to 4. For each fixed pairing a nonzero block-sum difference is rational iff Frobenius fixes its two blocks separately. The common kernel on the Klein four of any two distinct block interchange characters is trivial. At most one difference vanishes; hence the test is equivalent to all four roots being rational. For the character-product shortcut, use the three cube roots of unity:
$$
\prod_{w^3=h/2}(1+2zw)=1+8z^3(h/2)=(2z^4-1)^2.
$$
If there is no cube, Frobenius cycles the three pairings, so is a 3-cycle on the roots. If p≡2 mod 3 it fixes exactly one pairing and transposes the two others, so on roots it is either a transposition (fixed blocks, two rational roots) or a 4-cycle (interchanged blocks, no rational roots). This proves all cases, including the vanished-sum branch where using only the first square would give the wrong rule.

The older [four-terminal Hadamard cross-ratio archive](https://github.com/eliottcassidy2000/math/blob/07634289dc8ed333921f94906e4140187f642955/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/PROJECTIVE-MARKS.md) separated the harmonic and equianharmonic orbit sizes. Here the equianharmonic cross-ratio fixes the geometric pairing symmetry but not the rational directions: the residual data are the block interchange characters, and two block-sum reads give them on the cubic sheet.

## Geometric group and axis approach

The geometric generic group is exactly A4. Indeed the discriminant is −6912 h^4, so it is a square over an algebraically closed constant field, and the cubic pairing quotient is nontrivial because the valuations of 16h^2 at finite branch points are 2. An A4 subgroup mapping onto the cubic quotient either is A4 or has order three and fixes a root (there is no subgroup of order six: it would give a quotient of order two, whereas 3-cycles generate A4). A rational-function root of this monic polynomial must be a polynomial dividing z^4, thus m z^k for a constant m. At z=0 the Newton slopes are −3 and −1/3; the only candidate with integral order is k=3. Its z^4 coefficient forces 4m+1=0 and the z^8 coefficient 6m^2 is then nonzero. Thus the quartic is geometrically irreducible. Over Q(z) the discriminant is nonsquare, so the arithmetic generic group is S4 with quadratic constant field Q(sqrt(−3)) for this coordinate family.

The depressed variable s=T+z^3 gives
$$
s^4-6zh,s^2+4h(2z^4-1)s-3z^2h^2.
$$
At a nonzero fourth root of unity the two slopes are −1 and −1/3 in the local parameter; at 0 they are −3 and −1/3, and at infinity use F_z(T)=z^4T^4 F_{1/z}(1/T). There is one unramified branch and one tame cubic branch at each of the six axes, and no other ramification. Riemann–Hurwitz gives genus 3 for the normalized degree-four curve and genus 13 for the geometric Galois closure. Over Q_p, for a nonaxis parameter close to an axis at distance valuation m>0, the fractional branch has valuation m/3 (in the displayed local coordinate), so in particular it contributes no p-adic directions unless 3 divides m; the other branch is rational. This conclusion does not use a squarefree-fiber Hensel lift at the axis itself.

## Exact replay

The following checks the residue test directly against evaluation of every quartic over all 166 primes 5 through 997. Counts for 0,1,2,3,4 rational directions are 29,040; 24,304; 19,248; 0; 2,872. It tests 62 exceptional zero-sum fibers on the split-cubic side and 80 on the single-pairing side.

```js
function replay(bound) {
 const cnt=[0,0,0,0,0], ex=[0,0];let primes=0;
 for(let p=5;p<=bound;p++){
   if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))continue;
   primes++;
   const m=x=>((x%p)+p)%p, cubes=Array.from({length:p},()=>[]), squares=new Set();
   for(let x=0;x<p;x++){cubes[m(x*x*x)].push(x);squares.add(m(x*x));}
   for(let z=1;z<p;z++){
     const z2=m(z*z),z3=m(z*z2),z4=m(z2*z2);
     if(z4===1)continue;
     const h=m(z*(z4-1)), W=cubes[m(h*((p+1)/2))];
     let n;
     if(p%3===1){
       if(!W.length)n=1;
       else {const D=W.map(w=>m(1+2*z*w));n=D.every(d=>squares.has(d))?4:0;if(D.includes(0))ex[0]++;}
     } else {
       const d=m(1+2*z*W[0]);n=squares.has(d||3)?2:0;if(d===0)ex[1]++;
     }
     let actual=0;
     for(let t=0;t<p;t++)if(m((((t+4*z3)*t+6*z2)*t+4*z)*t+z4)===0)actual++;
     if(n!==actual)throw Error(JSON.stringify({p,z,n,actual,W}));
     cnt[n]++;
   }
 }
 return {primes,cnt,ex};
}
console.log(replay(997));
```
