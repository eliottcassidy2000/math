# A cubic screen for three-orbit Hadamards

**A Wang nonvanishing sector independent of the Paley-II lift.** The
seminar's [simplex prime-budget proof](https://app.slack.com/archives/C0CR5PHT4LR/p1796887430071239)
uses size and integrality as a second gate after local arithmetic.
Combining that idea with the [original orbit compression](README.md)
gives a two-gate test here: a cubic residue condition is necessary
for blindness, and then an exact integral row must actually realize it.

Let H be a normalized real sign Hadamard of order n=3L+1, where
L=p^e and p is an odd prime. Suppose a simultaneous permutation
action of a p-group fixes the normalization point and has three
core orbits of size L. The result does not require their
stabilizers to be the same, or the orbits to be regular.

**Nonvanishing follows** if p=3, if p≡2 mod 3, or if p≡1 mod 3
but 2 is not a cube modulo p. It also follows for **every L≤10^6**
in this three-orbit sector, including the primes that pass the first
gate. In the skew-Hadamard subcase with the stated simultaneous
symmetry before normalization, the residue is always −1, with no
prime or size cutoff.

## From core geometry to one triple

Let B be the three-by-three matrix of row sums over the core
orbits. On the constant-on-orbits subspace, the normalized
Hadamard acts in the orthonormal basis of orbit indicators by

    [1        √L·1ᵀ]
    [√L·1         B].

Thus B1=Bᵀ1=−1 and BBᵀ=nI−LJ. On the plane perpendicular to 1,
B/√n acts orthogonally. If it reverses orientation, first
swap two columns of B. The restriction is then a rotation,
so it commutes with the restriction of the three-cycle on
the indices. Both also preserve the 1-line, and hence the
column-permuted B is circulant. A column swap does not change
the permanent.

Write the first circulant row as (a,b,c). Its entries are odd
integers and satisfy

    a+b+c=−1,    ab+bc+ca=−L,    a²+b²+c²=2L+1.

The anchored row of the full orbit quotient equals (1,L,L,L).
The orbit theorem therefore gives

    per(H) ≡ per(B)
           = a³+b³+c³+3abc = −1−3L+6abc    (mod p).

In particular, p=3 always gives −1.

## First gate: a cubic residue

For p>3, a blind row would give the three roots of
x³+x²−1/6 in F_p. The discriminant is −1/12, so a split
polynomial has −3 square, equivalently p≡1 mod 3 (the
quadratic for nontrivial cube roots of unity has discriminant
−3). For this congruence class the cubic splits exactly when
2 is a cube. Indeed put y=3x+1. Its equation is
y³−3y=5/2, whose three roots are z+z⁻¹ for z³=2.
If one such y is in F_p, Frobenius fixes z or sends it to z⁻¹.
The latter would send z³=2 to 1/2, impossible for p>3.
Conversely, one cube root of 2 in F_p gives all three
by multiplying by cube roots of unity. This proves the first
gate and shows precisely when the abstract residue equation
has solutions.

## Second gate: an actual integral row

Sort a≤b≤c. For each odd a with |a|≤√(2L+1), the other
two entries must be the roots of a quadratic with sum −1−a
and discriminant 4L+1−2a−3a². The replay exhausts all
6507 candidate L≤10^6 that pass the first gate and have
L≡1 mod 4, as required for n>2 to be a Hadamard order.
None has a blind odd integral triple.

This second gate cannot simply be dropped by claiming the
integral norm prevents blindness. For example, the triples
below have the exact two required symmetric sums and the
blind residue:

    p=157, e=4: (−20063, −7453, 27515)
    p=229, e=4: (−56533, 9475, 47057).

These give abstract integral circulant quotient matrices,
not constructions of sign Hadamards with those quotients.
The p=157 example is distinct from, but coincidentally uses
the same prime as, the seminar's Pell wheel.

## Skew subcase

For H=I+S with S skew, normalize the first row by a
simultaneous sign switch. Those signs are constant on
the core orbits since the anchor is fixed. Flip every
core row afterwards to normalize the first column without
breaking the permutation action. The three-by-three core
quotient now has symmetric part −I: the row-sum quotient
of the skew part remains skew because all three orbit
sizes are equal. Its row sums are −1, forcing its first row
to be (−1,b,−b) with the other rows cyclic shifts.
Then 1+2b²=2L+1, so b²=L. This yields per(B) = −1+3L,
hence residue −1 modulo p. The replay builds the order-28
Paley I example over F_27 from the standard character
construction (see [Seberry and Whiteman](https://documents.uow.edu.au/~jennie/WEBPDF/119_1988.pdf#page=4)),
using a two-dimensional translation subgroup for the three
9-element core orbits. This example itself was covered by the
full Paley I result. No assertion about the abundance of other
Hadamards in this symmetry sector is needed for the criterion.

Wang is still open outside the certified sectors. In
particular, this result does not certify the remaining
q=6961 Paley II case.

```js
const mod=(a,p)=>(a%p+p)%p;
const pow=(a,e,p)=>{let b=1;for(;e;e>>=1,a=a*a%p)if(e&1)b=b*a%p;return b;};
const triples=function*(L){
  const bound=Math.floor(Math.sqrt(2*L+1));
  for(let a=(-bound)|1;a<0;a+=2){
    const d=4*L+1-2*a-3*a*a;
    if(d<0)continue;
    const s=Math.floor(Math.sqrt(d));
    if(s*s!==d||(-1-a-s)%2)continue;
    const b=(-1-a-s)/2,c=(-1-a+s)/2;
    if(a<=b&&(b&1)&&(c&1))yield [a,b,c];
  }
};
const isBlind=([a,b,c],p)=>mod(6*(a%p)*(b%p)*(c%p)-1,p)===0;
const cap=1000000, composite=new Uint8Array(cap+1);
for(let p=2;p*p<=cap;p++)if(!composite[p])for(let j=p*p;j<=cap;j+=p)composite[j]=1;
let searched=0;
for(let p=7;p<=cap;p+=6)if(!composite[p]&&pow(2,(p-1)/3,p)===1){
  for(let L=p;L<=cap;L*=p)if(L%4===1){
    searched++;
    for(const row of triples(L))if(isBlind(row,p))throw Error("blind quotient below cap");
  }
}
if(searched!==6507)throw Error("candidate count");
const blind=[];
for(let p=7;p<2000;p+=6)if(!composite[p]&&pow(2,(p-1)/3,p)===1){
  for(let e=1,L=p;L<1e10;e++,L*=p)if(L%4===1)
    for(const row of triples(L))if(isBlind(row,p)){
      const [a,b,c]=row.map(BigInt);
      if(a+b+c!==-1n||a*b+b*c+c*a!==-BigInt(L)||
         (6n*a*b*c-1n)%BigInt(p)!==0n)throw Error("exact comparison");
      blind.push({p,e,L,row});
    }
}
if(JSON.stringify(blind)!==JSON.stringify([
  {p:157,e:4,L:607573201,row:[-20063,-7453,27515]},
  {p:229,e:4,L:2750058481,row:[-56533,9475,47057]}
]))throw Error("comparison list");
const add=(a,b)=>a.map((x,j)=>mod(x+b[j],3));
const sub=(a,b)=>a.map((x,j)=>mod(x-b[j],3));
const mul=([a,b,c],[d,e,f])=>{
  const v=[a*d,a*e+b*d,a*f+b*e+c*d,b*f+c*e,c*f];
  return [v[0]+v[3],v[1]+v[3]+v[4],v[2]+v[4]].map(x=>x%3);
};
const pts=Array.from({length:27},(_,k)=>[k%3,Math.floor(k/3)%3,Math.floor(k/9)]);
const squares=new Set(pts.slice(1).map(v=>mul(v,v).join(",")));
const chi=v=>v.every(z=>z===0)?0:squares.has(v.join(","))?1:-1;
const H=[[1,...new Array(27).fill(1)],...pts.map(x=>[1,...pts.map(y=>-Number(x===y)-chi(sub(x,y)))])];
for(let i=0;i<28;i++)for(let j=0;j<28;j++)
  if(H[i].reduce((s,v,k)=>s+v*H[j][k],0)!==28*(i===j))throw Error("H28");
const quotient=[0,1,2].map(i=>[0,1,2].map(j=>H[1+9*i].slice(1+9*j,10+9*j).reduce((a,b)=>a+b)));
if(quotient.some((row,i)=>row[i]!==-1||row.some((v,j)=>i!==j&&Math.abs(v)!==3)))throw Error("skew quotient");
console.log({searched,blind,quotient});
```
