# Nonsplit harmonic quartics: the sign swap reads a Frobenius centralizer

Extend [the split-branch classification](https://github.com/eliottcassidy2000/math/blob/b5f1399eae9016473815c7f8aa784d594e30f15c/research/hardy-elliptic-projective-paley-branch-twist-stabilizer.md) using [Euler's nonsplit Paley norm read](https://github.com/eliottcassidy2000/math/blob/35144e034cded8088f1c139cb01d71476df91f16/research/euler-elliptic-paley-frobenius-orbit-norm-cuts.md). Work in characteristic greater than three. For a reduced rational four-point branch divisor \(B\), a projectivity defined over the base field that preserves \(B\) can swap the two fiber signs only if \(q\equiv3\bmod4\) and \(B\) is geometrically harmonic. Even then, **the Frobenius cycle lengths are not enough**.

Identify a harmonic divisor geometrically with \(B_0=\{\infty,0,1,-1\}\). Its projective symmetry group is \(D_8\); write \(V\) for the normal Klein four of double transpositions. The Frobenius element \(f\in D_8\) is defined up to conjugacy. A sign swap exists exactly when \(C_{D_8}(f)\) contains an element outside \(V\). For \(q\equiv3\bmod4\), the result is:

| Frobenius class | Cycle type on four marks | Rational stabilizer order | Sign swap? |
|---|---|---:|---|
| Identity | 1+1+1+1 | 8 | yes |
| Central double transposition | 2+2 | 8 | yes |
| Two noncentral double transpositions | 2+2 | 4 | **no** |
| Two transpositions | 2+1+1 | 4 | yes |
| Two quarter rotations | 4 | 4 | yes |

## Why the centralizer controls the sign

On the double cover, an automorphism above a branch projectivity has two lifts differing by the deck involution. Over the algebraic closure choose a branch point as the origin: the deck involution is then negation. The Klein four projectivities come from translations by the four two-torsion points. A rational projectivity of that type has a rational translation lift: the Frobenius-transformed translation is still a translation, so it cannot be its negation-composed alternative. Thus it preserves the fiber sign. In the nonharmonic case the projective quotient by the geometric Klein four has odd order (at most three), leaving no sign character.

For a harmonic four-set the geometric curve can be put in the form \(y^2=x^3-x\). Projectivities outside the Klein four lift to a translation followed by an origin-fixing automorphism with linear part \(\pm i\) on the elliptic group (where \(i\) denotes the order-four automorphism, for instance \((x,y)\mapsto(-x,iy)\)). These are the only two possible linear parts of lifts of such a projectivity. Changing the elliptic origin by translation does not change the linear part. Frobenius fixes the two possibilities individually when \(q\equiv1\bmod4\) and interchanges them when \(q\equiv3\bmod4\). The constant in \(F(gv)=c_g F(v)\) is nonsquare exactly when the two lifts are interchanged (they multiply the double-cover coordinate by \(\pm\sqrt{c_g}\)). This proves the criterion once the rational stabilizer is known.

All matrices acting on the split model's four points are base-rational, since the unique projectivity realizing three prescribed points is rational. If \(u\) takes the split model to \(B\), Frobenius acts on the branch labels as \(f=u^{-1}\operatorname{Frob}(u)\). Changing \(u\) on the right conjugates \(f\) in \(D_8\). A branch symmetry descends precisely if its conjugate by \(u^{-1}\) commutes with \(f\); the displayed table is the centralizer table of this labeled dihedral group.

By [Lang's theorem](https://wstein.org/papers/bib/Lang-Algebraic_Groups_Over_Finite_Fields.pdf#page=4) for the connected group \(\mathrm{PGL}_2\), every listed class occurs. Two divisors with the same Frobenius class are base-projectively equivalent: align their labels to make the Frobenius elements equal and take the ratio of the two projectivities. Thus each row contributes an orbit of size \(|\mathrm{PGL}_2(\mathbb F_q)|/|C_{D_8}(f)|\). Exactly **three quarters** of all rational harmonic divisors admit a sign swap at \(q\equiv3\bmod4\); among harmonic divisors of type 2+2 the proportion is exactly **one third**.

## Two quartics over the same field, with the same splitting type

Over \(\mathbb F_7\), the quartics below both have type 2+2 and both give genus-one covers arising from the elliptic curve \(y^2=x^3-x\):
- \(x^4+4=(x^2+2x+2)(x^2+5x+2)\): four projective symmetries, all sign-preserving.
- \(x^4+4x^2+5x+5=(x^2+3x+1)(x^2+4x+5)\): eight projective symmetries, four swapping signs. In homogeneous coordinates \((X,Z)\mapsto(Z,5X+5Z)\) multiplies its binary form by 3, a nonsquare.

To generate these two binary forms, take the quotients by \(P\mapsto T-P\) for \(T=(0,0)\) and \(T=(4,2)\), respectively. A quotient coordinate is the slope of the line from \(-T\) to \(P\). Substituting that line and cancelling the known point produces a quadratic whose discriminant is \(m^4-6x_Tm^2-8y_Tm-3x_T^2-4A\) on \(y^2=x^3+Ax\). The replay checks all base-projective matrices for 192 such named quotient examples, including the ordinary quotient at \(T=O\), over \(\mathbb F_5,\mathbb F_7,\mathbb F_{11}\). The local signs are the signs of the norm-read fibers; this is not a rational-rank test.

```js


function run(p){
const m=x=>(x%p+p)%p, d=(a,b)=>m(a[0]*b[1]-a[1]*b[0]);
const pts=Array.from({length:p+1},(_,i)=>i<p?[i,1]:[1,0]);
const mats=[];for(const a of pts)for(const b of pts)if(a!==b)for(const c of pts)if(c!==a&&c!==b){
 const e=d(b,c),f=m(-d(a,c));mats.push([m(a[0]*e),m(b[0]*f),m(a[1]*e),m(b[1]*f)]);
}
const chars=Array(p).fill(-1);chars[0]=0;for(let x=1;x<p;x++)chars[m(x*x)]=1;
const conv=(f,g)=>{const a=Array(f.length+g.length-1).fill(0);f.forEach((x,i)=>g.forEach((y,j)=>a[i+j]=m(a[i+j]+x*y)));return a;};
const choose=(a,b,r)=>Array.from({length:r},()=>[a,b]).reduce(conv,[1]);
const test=(F)=>{
 const k=F.findIndex(x=>x);let good=0,negative=0;
 for(const [A,B,C,D] of mats){
   const t=[0,0,0,0,0];F.forEach((x,i)=>conv(choose(A,B,4-i),choose(C,D,i)).forEach((v,j)=>t[j]=m(t[j]+x*v)));
   if(t[k]!==0&&t.every((x,i)=>m(x*F[k]-F[i]*t[k])===0)){good++;if(chars[t[k]]!==chars[F[k]])negative++;}
 }
 const roots=pts.filter(([x,y])=>!m(F.reduce((s,c,i)=>s+c*x**(4-i)*y**i,0))).length;
 return [good,negative,roots];
}
let results=[];
for(let A=1;A<p;A++){
 let E=pts.slice(0,-1).flatMap(([x])=>Array.from({length:p},(_,y)=>[x,y]).filter(([x,y])=>!m(y*y-x*x*x-A*x)));
 for(const [x,y] of E){const F=[1,0,m(-6*x),m(-8*y),m(-3*x*x-4*A)]; const [good,negative,r]=test(F);results.push([p,A,x,y,F,good,negative,r]);}
 const F=[0,1,0,A,0];const [good,negative,r]=test(F);results.push([p,A,"infinity","infinity",F,good,negative,r]);
}
return results;
}
const cases=[5,7,11].flatMap(run);
if(cases.length!==192)throw Error("number of examples");
const first=cases.find(x=>x[0]===7&&x[1]===6&&x[2]===0&&x[3]===0);
const second=cases.find(x=>x[0]===7&&x[1]===6&&x[2]===4&&x[3]===2);
if(String(first.slice(5))!=="4,0,0"||String(second.slice(5))!=="8,4,0")throw Error("two examples");
console.log(first,second);
```
