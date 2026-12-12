# Composite antipodal clocks form a CRT monoid, with exact rotation and mirror counts

The [dyadic clock group](https://github.com/eliottcassidy2000/math/commit/a7a8c4433de8911928184d35b56d896d7bd9a537) has a composite-length extension. The [quartic all-length reconstruction](https://github.com/eliottcassidy2000/math/commit/ff3b262818e628eb49c21cce286a4aaa18ee7c66) can feed it after the read. At composite length the correct object is a **monoid**, not a group: the odd cyclotomic slots can vanish or become nonunits, while the bottom dyadic slot remains a unit.

Let d=Dm with D a power of 2 and m odd. Encode the first half of the binary antipodal clock by P of degree <d with signs as coefficients. Normalize A=(1−X)P/2 in the integral ring Z[X]/(X^d+1), then reduce modulo 2. This is well-defined because for the all-plus reference A=1; changing signs adds (1−X) times a binary polynomial. In R=F₂[X]/(X^d+1) the result is a bijection from half-words modulo global sign onto
```
S = {A in R : A(1)=1}.
```
The kernel on flip polynomials is the annihilator of 1−X, spanned by the all-ones polynomial. Multiplying by X is physical rotation, so the clock classes form the quotient monoid S/<X>. Reflection is X↦X^(-1) on classes, since conjugating the normalizing factor adds only a signed rotation phase. Multiplication here is the normalized polynomial operation, not coordinatewise multiplication of the original words.

## Every support sector has a fixed orbit size

Factor X^m+1 over F₂ as (X+1) product f_i, with each f_i irreducible and f_i!=X+1, and write n_i=deg f_i, ell_i=ord(X mod f_i). The ring decomposes into one dyadic slot modulo (X+1)^D and one slot modulo f_i^D per i. The dyadic component is any unit, and all other components are arbitrary. If a nonzero slot i has f_i-adic valuation v_i, take 0≤v_i<D, and set v_i=D for the zero slot. Products add these valuations truncated at D.

The actual full signed clock has least period
```
2D lcm(ell_i : v_i<D).
```
Indeed its dyadic unit is fixed modulo global sign only after a rotation divisible by D. For X^(Dj), in slot i the multiplier is identically 1 if ell_i|j (by Frobenius at exponent D), and X^(Dj)−1 is a unit otherwise. Thus the odd part of the return length is the least common multiple over nonzero slots, **independent of how high their nonzero valuations are**. At that first quotient return the original word's sign must flip, because raising that rotation to the odd complementary factor gives the antipodal rotation, which flips the sign.

There are 2^(D−1) dyadic units. In slot i there is one zero and, for v_i<D, there are
```
2^(n_i (D−v_i)) − 2^(n_i (D−v_i−1))
```
choices at valuation v_i. Multiply those quantities and divide by D lcm(ell_i : v_i<D) to get the exact number of rotation classes in the sector. Thus a cyclotomic support with several charts needs only its lcm to count rotational freedom, though it needs the actual local phases to reconstruct its word.

## Blue versus paired classes for the entire clock space

Let N(d) be the rotation-class count. Burnside equivalently gives
```
N(d) = [sum_(r|m) phi(r) 2^(d/r)] / (2d).
```
A rotation by j has gcd(j,2d) orbits. If d lies in its generated subgroup, a fixed word would equal its antipodal flip and is impossible. Otherwise the orbits pair off antipodally, giving exactly 2^(gcd(j,2d)/2) words. Summing these cases yields the formula.

Among the rotation classes, exactly 2^(ceil(d/2)−1) are fixed by reflection. To prove it count reflections j→c−j on all 2d sites. If c≡d mod 2 such a reflection sends some site to its antipode and fixes no admissible word. For the other d reflections, the antipodal pairs form d/2 two-cycles if d is even, or (d−1)/2 two-cycles plus one fixed pair if d is odd. Their contributions are each 2^ceil(d/2). Dividing by the group order in dihedral Burnside gives the claimed number of fixed rotation classes. The remaining rotation classes form genuine converse pairs. For d=6 there are six rotation classes, four mirror fixed and one pair; for d=12 there are 172 classes, 32 mirror fixed and 70 pairs. This identifies an exact blue/pair census without assuming the composite clock space is free or a group.

## Replay

The replay compares support periods and reflection counts on 8,664 literal rotation classes. It uses the full signed rotation of the half-word, independent of the unit action.

```js
function replay(){
const deg=x=>31-Math.clz32(x),R=(x,f)=>{while(x&&deg(x)>=deg(f))x^=f<<(deg(x)-deg(f));return x;};
function fac(x){const res=[];
 for(let f=3;deg(f)<=deg(x);f+=2)if(!R(x,f)){
  res.push(f);let q=0;while(x){const j=deg(x)-deg(f);q^=1<<j;x^=f<<j;}x=q;
 }
 return res;
}
const gcd=(a,b)=>!b?a:gcd(b,a%b),phi=m=>Array.from({length:m},(_,i)=>i).filter(x=>gcd(m,x)===1).length;
let orbitChecks=0,results=[];
for(const d of [3,5,6,8,9,10,12,15,18]){
 const D=d&-d,m=d/D,J=(1<<d)-1,Fs=fac((1<<m)|1).filter(x=>x!==3);
 const ell=Fs.map(f=>Array.from({length:m},(_, j)=>j+1).find(j=>!R((1<<j)|1,f)));
 const rotate=x=>((x<<1)&J)|((x>>(d-1)^1)&1);
 const seen=new Set();let co=0,self=0;
 for(let x=0;x<=J;x++)if(!seen.has(x)){
  const A=1^x^((x<<1)&J)^((x>>(d-1))&1);
  let a=1;
  Fs.forEach((f,j)=>{let F=0;for(let i=0;i<=deg(f);i++)if(f>>i&1)F|=1<<(D*i);
  if(R(A,F))a=a*ell[j]/gcd(a,ell[j]);});
  let y=x,k=0;const Q=new Set();
  do{Q.add(y);seen.add(y);k++;y=rotate(y);}while(y!==x);
  if(k!==2*D*a)throw Error(["period",d,x,k,2*D*a]);orbitChecks++;
  let g=0;for(let j=0;j<d;j++) if(j?((x>>(d-j)&1)^1):(x&1))g|=1<<j;
  if(Q.has(g))self++;
  co++;
 }
 const burn=Array.from({length:m},(_,i)=>i+1).filter(x=>m%x===0).reduce((a,t)=>a+phi(t)*2**(d/t),0)/(2*d);
 if(co!==burn||self!==2**(Math.ceil(d/2)-1))throw Error(["orbit count",d,co,burn,self]);
 results.push([d,co,self,(co+self)/2]);
}
return {orbitChecks,results};
}
console.log(replay());
```
