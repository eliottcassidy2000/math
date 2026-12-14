# A single cubic-residue read decodes the Hall isogeny and the oriented Frobenius

Take the Hall cubic f_k(X)=X³−X²+3k²X−k² over F_p, p>3, k≠0, with nonzero d=−27k⁴+9k²−1. If d is nonsquare the type is (1,2). Otherwise choose a square root s of d. The [Hall ordered-root isogeny](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md) identifies the three cyclically ordered roots above this sheet with the preimages of
```
P=(Z,Y)=(3−27k², −27ks) on E1:Y²=Z³−27
```
under Φ:E0→E1, E0:y²=z³+1. Here is an explicit **cubic residue** implementation, including the orientation of the Frobenius cycle.

Put w²=−3 in the smallest field F containing F_p and w, and r=3w. Set δ=Y−r. If δ=0, replace Y by −Y and switch the oriented sheet before applying the test, or use the opposite pole; the underlying splitting type is unchanged. Then:
- f_k splits if and only if δ^((|F|−1)/3)=1.
- Otherwise f_k is irreducible. For a chosen primitive cube root ζ, label the cyclic order by the cube roots t_j=ζ^j t of δ as specified below. If w is in F_p, Frobenius shifts this order by the exponent of χ₃(δ)=δ^((p−1)/3) in base ζ. If w is not in F_p, the shift is the exponent of χ₃(δ)^(−1), now taking χ₃ over F_(p²).

This is quantified on the same finite family and shares its prerequisite of square discriminant. It works in both congruence lanes without requiring the finite elliptic group order, and it recovers the cyclic orientation rather than only the total count. It is neither a claim about unmarked primes across fixed number fields nor about the fixed-order Erdős #600 gap.

## Direct implementation and inverse

For Q=(z,y) on E0 with Φ(Q)=P and z≠0, the rational functions in Φ give
```
Y−3w = [ y(y²−9)−3w(y²−1) ]/(y²−1) = ((y−w)/z)³.
```
Likewise Y+3w=((y+w)/z)³. This is an explicit Kummer coordinate, not an empirical observation about point counts. Given any cube root t of δ, put T=Z/t, so T³=Y+r by (Y−r)(Y+r)=Z³. Then
```
z = 2w/(T−t),       y = w(T+t)/(T−t).
```
The denominator is not zero since T³−t³=6w≠0. These formulas give (y−w)/z=t and (y+w)/z=T. The relation of their cubes implies T²+Tt+t²=3z, which reads 3(y²−1)/z²=3z and hence puts Q on E0. Recover (Z=z+4/z²) from Tt and recover Y from the displayed cube formulas. Thus all three root labels and the full inverse isogeny fiber are obtained by a cube-root extraction. If a specific original cubic root is desired, apply the unique vertical-sheet lift in the ordered-root construction and take X=k/r₀ for its first coordinate r₀; this last r₀ is not the constant r=3w used above.

When w∈F_p, Frobenius on Q simply raises t to the pth power, giving t↦χ₃(δ)t. When w∉F_p, the fixed-coordinate definition of t for the new Q is T^p. Here Z≠0, w^p=−w, and ζ^p=ζ^(−1). Put κ=t^p/T=t^(p+1)/Z; then κ³=1, and
```
χ₃(δ) = t^(p²−1) = (κ Z)^(p−1) = κ,     T^p = t/κ.
```
This establishes the stated reversal and shows directly that all three Q are F_p-rational iff the character is trivial, including when the cube root was extracted over F_(p²). The orientation rules refer to the chosen w, ζ and discriminant sheet; they are not a canonical orientation of unmarked Frobenius.

For consistency, replacing s by −s swaps Y and −Y. When both pole values are nonzero it takes the cubic character to its reciprocal, because the two values multiply to −Z³. This leaves membership intact, while reversing the named cycle. The exceptional Y=r necessarily has Z=0 and can occur only in the split w lane. Negating Y gives nonzero δ and the inverse above works with T=0. The three purely local phases, not a separately supplied ordering of unrelated prime fibers, are what this character measures.

## Exact replay

The following checks 1,212 nonzero separable parameters at the 25 primes p>3 through 106, including 598 square-discriminant parameters, 176 splits and 12 pole switches. Every reconstructed preimage for a split parameter is checked to lie in F_p and to map to P.
```js
const primes=Array.from({length:107},(_,p)=>p).filter(p=>p>3&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
let sep=0,even=0,split=0,zero=0;
for(const p of primes){
 const mod=x=>(x%p+p)%p, pair=(a,b=0)=>[mod(a),mod(b)], one=[1,0], mul=([a,b],[c,d])=>pair(a*c-3*b*d,a*d+b*c), key=x=>x.join(), inert=p%3===2,Q=inert?p*p:p;
 const pow=(x,n)=>{let a=one;while(n){if(n%2)a=mul(a,x);x=mul(x,x);n=Math.floor(n/2);}return a;};
 const sub=([a,b],[c,d])=>pair(a-c,b-d), div=(a,b)=>mul(a,pow(b,Q-2));
 const sq=new Map;for(let x=0;x<p;x++)sq.set(mod(x*x),x);
 const w=inert?[0,1]:pair(sq.get(mod(-3)));
 const rootCubes=new Map;
 for(let a=0;a<p;a++)for(let b=0;b<(inert?p:1);b++)rootCubes.set(key(pow(pair(a,b),3)),pair(a,b));
 for(let k=1;k<p;k++){
  const d=mod(-27*k**4+9*k*k-1);if(!d)continue;sep++;
  let roots=0;for(let x=0;x<p;x++)roots+=+(mod(x**3-x*x+3*k*k*x-k*k)===0);
  if(!sq.has(d)){if(roots!==1)throw Error([p,k,d,roots]);continue;}even++;
  const Z=pair(3-27*k*k);let Y=pair(-27*k*sq.get(d));let D=sub(Y,mul(pair(3),w));
  if(key(D)==="0,0"){zero++;Y=sub([0,0],Y);D=sub(Y,mul(pair(3),w));}
  const ok=key(pow(D,(Q-1)/3))==="1,0";
  if(ok!==(roots===3))throw Error([p,k,D,roots]);
  if(!ok)continue;split++;
  const t=rootCubes.get(key(D)),T=div(Z,t);
  const z=div(mul(pair(2),w),sub(T,t)), y=div(mul(w,sub(T,sub([0,0],t))),sub(T,t));
  if(z[1]||y[1])throw Error("preimage not rational");
  if(key(pow(y,2))!==key(sub(pow(z,3),pair(-1))))throw Error("E0 equation");
  const z3=pow(z,3);
  if(key(div(sub(z3,pair(-4)),pow(z,2)))!==key(Z)||key(div(mul(y,sub(z3,pair(8))),z3))!==key(Y))throw Error("isogeny");
 }
}
return [primes.length,sep,even,split,zero];
```
