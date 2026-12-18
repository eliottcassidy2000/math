# Five Hasse reads are the sharp boundary for a valuation-only Smith profile

Read value and first Hasse derivative at 0 and 8, and value at either 4 or 28. The labeled valuations of the three differences are (3,2,2) in both cases. Yet the Smith exponents over Z₂ are respectively **(0,0,4,7,9)** and **(0,0,4,8,8)**. The total loss is unchanged. The missing mark is a single conditional bit.

This is minimal in total reads. With at most four reads, either there is at most one nonsingleton packet (covered by the [weighted Newton theorem](https://github.com/eliottcassidy2000/math/blob/7b0a2b5307a406e93ea573764a4e4c13c079699c/research/witt-one-hasse-packet-weighted-newton-all-depth.md)), or there are just two double centers. For any two centers, translation and unit rescaling send the pair to 0,p^b. These are integral basis transformations, with unit factors on the Hasse rows, so the labeled tree determines the Smith form. This also handles the other five-read shape with two nonsingleton centers, (3,2).

## Complete formula at five reads

Put double packets at 0,d and the singleton at c. By interchanging double centers and translating if necessary, make a=v_p(c)≥v_p(c−d); write b=v_p(d). After the two unit pivots, the matrix is
```
d²   d³    d⁴
2d   3d²   4d³
c²   c³    c⁴
```
Let J₁,J₂,J₃ be the valuations of its determinantal divisors. The Smith exponents are (0,0,J₁,J₂−J₁,J₃−J₂), where J₁=min(2a,2b,b+v_p(2)) and J₃=4b+2a+2v_p(c−d). The two-by-two divisor is
```
4b                                   if a≥b,
b+3a                                 if a<b, p odd,
b+3a+1                               if p=2, b≥a+2,
min(4a+4,5a+2,b+2a+v₂(2c−3d))        if p=2, b=a+1.
```

For a direct check, the nine minors up to signs are
```
d⁴,               2d⁵,                     d⁶
d²c²(c−d),         d²c²(c²−d²),              d³c³(c−d)
dc²(2c−3d),        2dc²(c²−2d²),             d²c³(3c−4d).
```
If a≥b, both singleton differences have valuation at least b and d⁴ attains the minimum. Otherwise both differences have valuation a. The minor dc²(2c−3d) attains the minimum at odd p and on the nonresonant dyadic branch. At the resonance, 2c and 3d have the same valuation; the competing minima come from d⁴ and 2dc²(c²−2d²). Expanding the determinant gives d⁴c²(c−d)².

## One bit, paid only at resonance

Under p=2, b=a+1 and a≥2, write c=2^a u and d=2^(a+1) v with u,v odd. The sole additional test is u≡v mod 4:
* If they agree, the last three losses are (a+2,3a+1,4a+1).
* If they disagree, they are (a+2,3a+2,4a).

The other minors hide the bit for a=0,1. The test is unaffected by swapping the double centers: u becomes u−2v and v becomes −v, so u−v modulo 4 is unchanged. It is also invariant under multiplying all differences by a common unit. For fixed double centers and fixed resonant tree, precisely half the singleton residues modulo 2^(a+2) have each profile; each of the two classes continues to contribute half at every higher modulus. Thus reading further unit digits cannot change the answer in this shape. Outside this regime one can discard all unit digits. This is a local Smith theorem, not a global height bound or cross-prime gluing result.

## Independent exact replay
```js
const v=(x,p)=>{if(!x)return Infinity;let n=0;while(x%p===0n){n++;x/=p;}return n;};
function formula(c,d,p){
 if(v(c,p)<v(c-d,p))c=d-c;
 const a=v(c,p),b=v(d,p);
 const j1=Math.min(2*a,2*b,b+v(2n,p));
 const j2=a>=b?4*b:p!==2n?b+3*a:b>=a+2?b+3*a+1:Math.min(4*a+4,5*a+2,b+2*a+v(2n*c-3n*d,p));
 const j3=4*b+2*a+2*v(c-d,p);
 return [0,0,j1,j2-j1,j3-j2];
}
function minors(c,d,p){
 const B=[[d*d,d**3n,d**4n],[2n*d,3n*d*d,4n*d**3n],[c*c,c**3n,c**4n]];
 const D=(x,y)=>x[0]*y[1]-x[1]*y[0];let j2=Infinity;
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)for(let i=0;i<3;i++)for(let j=i+1;j<3;j++)
 j2=Math.min(j2,v(D([B[a][i],B[a][j]],[B[b][i],B[b][j]]),p));
 const j3=v(B[0][0]*D(B[1].slice(1),B[2].slice(1))-B[0][1]*D([B[1][0],B[1][2]],[B[2][0],B[2][2]])+B[0][2]*D(B[1].slice(0,2),B[2].slice(0,2)),p);
 const j1=Math.min(...B.flat().map(x=>v(x,p)));
 return [0,0,j1,j2-j1,j3-j2];
}
let n=0;
for(const p of [2n,3n,5n,7n])for(let c=-70n;c<=70n;c++)for(let d=-70n;d<=70n;d++){
 if(c===d||!c||!d)continue;
 if(String(formula(c,d,p))!==String(minors(c,d,p)))throw Error([c,d,p].join());
 n++;
}
console.log(n,formula(4n,8n,2n),formula(28n,8n,2n));
```
The replay checks all 77,840 signed center pairs at primes 2, 3, 5, 7 against direct determinantal minors.

The extra mark is analogous to the independent [midpoint bit for the (3,3,2) packet](https://github.com/eliottcassidy2000/math/blob/be6e22c08773ab9ab6a8f10d41ccb1b7a909a795/research/witt-wild-three-center-midpoint-smith-profile.md): in both cases the tree and determinant hold still, but here five reads suffice and the needed digit is classified for all centers.
