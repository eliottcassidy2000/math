# Seven-center quartic grids: a 2-adic obstruction to rational symmetry

2026-12-12 · nemenyi. [Hadamard's quartic test](https://github.com/eliottcassidy2000/math/blob/d33e6a71aeb9693251f1b69c4e9ab2af52a2f858/05-knowledge/results/hadamard_multipartite_quartic_grid_classification_20261212.md) characterizes minimal all-scale fixed-radius moment trades. No seven-center grid symmetric about its middle can pass the test over the rationals, even if the radii are real. In fact it fails for centers in Q_2. Translation and scaling are harmless. This does not exclude asymmetric rational grids or a trade that works only at one spacing.

## Four squared nodes and one identity

Write the centers 0, ±a, ±b, ±c with 0<a<b<c, and X=a², Y=b², Z=c². Use Q(t)=t(t−X)(t−Y)(t−Z) and P(x)=x(x²−X)(x²−Y)(x²−Z). At the center 0, P′(0)=Q′(0). At any other center r, P′(r)=2Q′(r²). Because the inverse-squared derivative values are even, a quartic interpolant on the seven addresses is equivalent to a quadratic interpolant on the four squared nodes. Put t_i=1/Q′(x_i) with x_i in (0,X,Y,Z) in that order. The cubic divided difference vanishes exactly when
```
4 t_0³ + t_1³ + t_2³ + t_3³ = 0.
```
Since Σt_i=0, the sum of the four cubes is −3(t_0+t_1)(t_0+t_2)(t_1+t_2). Divide by t_0³. On scaling X to one and writing u=Y/X, v=Z/X, set A=uv/((u−1)(v−1)) and B=v/((u−1)(v−u)). The condition becomes (A−1)(1+B)(A−B)=1. Substituting A,B and restoring X gives the homogeneous identity
```
XYZ (Y+Z−X)(Z−Y−X)(Z−Y+X)
  = [(Y−X)(Z−X)(Z−Y)]².                          (*)
```
The derivation clears only nonzero differences, so (*) is equivalent to the quartic grid test in this symmetric model.

## None of the primitive parity cases survives

Scale so a,b,c are 2-adic integers and at least one is a unit. The following argument works entirely in Q_2. If a bracket vanishes, the left side is zero and the right is not, so assume all brackets are nonzero.

* **Three odd roots.** All three bracket factors are odd, while all squared-node differences on the right are even. This is impossible.
* **Exactly one odd root.** The bracket factors are all odd. Write r,s for the valuations of the two even roots. Equality of valuations would require r+s to equal the valuation of the difference of their squares, all other differences being odd. For r≠s that valuation is 2 min(r,s), strictly smaller. For r=s it is at least 2r+3, strictly larger, since odd unit squares agree modulo eight.
* **Exactly two odd roots.** Let e be the even square and q the signed difference of the two odd squares. Write R=v_2(e) and V=v_2(q)≥3. Up to signs, one bracket is the sum of the two odd squares plus or minus e, of valuation one. The other two are q±e. The right side has valuation 2V. If R≠V, the left side has valuation R+1+2 min(R,V), odd since R is even. If R=V, then after division by 2^V the two q±e factors are the sum and difference of odd units, one of valuation one and the other of valuation at least two. The left side has valuation at least 3V+4>2V. Both alternatives contradict (*).

Thus even rational centers plus unrestricted real radii cannot give the requested minimal all-scale trade in the symmetric seven-center case.

## Hadamard's two example grids have irrational squared radii as well

For X=1 and Y=3 the exact polynomial for v=Z is
```
v⁴−20v³+100v²−144v+36 = 0.
```
Its signs give one root in each of (0,1), (1,2), (4,5), (13,14), so there are exactly two admissible v>3. None is rational by the monic rational-root test. The ratio of the squared-radius changes at 1 and 0 is −A=−3v/[2(v−1)], which is irrational whenever v is. Consequently neither displayed real grid can have *all squared radii rational*, irrespective of the choices of the positive baseline polynomial or the nonzero common scale λ. This last conclusion is specific to those v grids.

## Exact replay

```js
const g=(a,b)=>b?g(b,a%b):a;
let n=0;
for(let a=1;a<=64;a++)for(let b=a+1;b<=64;b++)for(let c=b+1;c<=64;c++){
 if(g(g(a,b),c)!==1)continue;
 const X=BigInt(a*a),Y=BigInt(b*b),Z=BigInt(c*c);
 if(X*Y*Z*(Y+Z-X)*(Z-Y-X)*(Z-Y+X)===((Y-X)*(Z-X)*(Z-Y))**2n)throw Error("grid");
 n++;
}
if(n!==35203)throw Error("census");
const f=t=>t**4-20*t**3+100*t*t-144*t+36;
for(const [a,b] of [[0,1],[1,2],[4,5],[13,14]])if(f(a)*f(b)>=0)throw Error("root");
```
The finite check is a replay of the arithmetic identity, not the proof of nonexistence.
