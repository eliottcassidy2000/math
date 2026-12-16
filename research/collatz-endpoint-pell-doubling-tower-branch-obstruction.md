# No doubling tower splits the mandatory minus repeated-phase branch

The [endpoint Pell clock and repeat-twist obstruction](https://github.com/eliottcassidy2000/math/blob/410cc5a6bb86b8614405e7ac7b81c5850c3d19d3/research/collatz-singleton-endpoint-pell-repeat-twist-obstruction.md) leaves open passage to covers of the Pell conic. The full **power-of-two tower** of its norm-one torus still cannot supply both repeats by rational regular factorization. This is uniform in the positive rational twist and in the rational base point used to identify the conic with its torus. It does not exclude odd-degree covers, nonregular factors, other Pell parameters, or varying integer factorizations at individual orbit points.

## The surviving nonsquare norm

Write the conic (X^2-DU^2=E) and fix a rational point ((X_0,U_0)). Consider the branch divisor (X^2=B), assuming (B>0) is nonsquare and (B\ne E). Put (x=\sqrt B), (A=\mathbb Q(x)). Suppose the branch fiber is nonsplit over (A): then (F=A(U)) with (U^2=(B-E)/D) is quadratic over (A). The relative torus coordinates of the branch are
```
a₀=(X₀x−D U₀U)/E,    b₀=(X₀U−U₀x)/E,    a₀²−D b₀²=1.
```
The norm down this quadratic extension has the exact forms
```
N_F/A((1+a₀)/2)=(X₀+x)²/(4E),
N_F/A((1−a₀)/2)=(X₀−x)²/(4E).
```
They follow by multiplying the two choices (U,−U) and substituting (X_0^2-DU_0^2=E). Neither numerator vanishes because (B) is nonsquare. Hence if (E) is nonsquare in (A), **both** half-traces are nonsquares in (F).

Under the multiplication-by-(2^j) torus cover, the trace coordinate must satisfy (T_{2^j}(a_j)=a_0), with (T_n) the Chebyshev polynomial. At the first doubling, (a_1^2=(1+a_0)/2) is irreducible. For a later step put (n=2^{j-1}\ge2) and suppose (T_n(t)-a_0) irreducible. Its leading coefficient is (2^{n-1}) and (T_n(-1)=1). Evaluating at −1 gives
```
N_{F(a_(j−1))/F}((1+a_(j−1))/2)=(1−a₀)/2^(2n−1).
```
This is the same square class as the other half-trace ((1-a_0)/2); thus the next quadratic is again irreducible. The other torus coordinate introduces no unknown degree: multiplying (a_j+b_j\sqrt D) gives (b_0=b_j,U_{2^j-1}(a_j)), where (U_n) is the second Chebyshev polynomial. Here (b_0\ne0) since (X_0\ne\pm\sqrt B). Consequently the whole inverse image of the branch is a single closed point of degree (4\cdot2^j) over Q, not two independently factorable halves.

The pulled-back product has simple zeros there, since the torus cover is étale. A factorization of that product into rational regular functions on the affine Pell conic would allocate this one prime divisor to one factor; the other must be a unit. In the endpoint application (D) is nonsquare (the Pell case); the only rational regular units are constants, since the two conjugate points at infinity must carry equal valuations in a rational unit divisor of degree zero. Thus no balanced nonconstant regular factorization arises. If (D) were square, the argument still rules out a decomposition of the zeros but the unit group is different.

## Apply to the actual strips

On minus take (E=803149). For phase (y=4l) and integral offset (c), the branch parameter is (B=895^2-8496c/l). In the exact strip scans at phases 7316, 7544 and 7708, every noncentral offset has (B>0), (B\ne E), (B) nonsquare and (B/E) nonsquare. Thus (E) is nonsquare in (mathbb Q(\sqrt B)). Of the noncentral offsets there are **15, 0, 0**, respectively, with (B>E). In particular every noncentral 7544 or 7708 product has (B<E), so its branch is nonsplit on *every* positive twist before doubling. The theorem preserves that obstruction through the entire tower.

Every one of the twenty singleton-6016 minimum-phase menus needs a repeat at 7544 or 7708, in addition to 7316, and since the center product is unique at a phase a repeat uses at least one noncentral offset. This gives the stated barrier. The endpoint products themselves are not covered by the argument: they have (B=E) and already scale together on the existing Pell orbit.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r},g=(a,b)=>b?g(b,a%b):a;
function window(y,r,j){
 const d=a.map(x=>(x*j-4*r+6144)%6144);
 const I=a.flatMap((x,i)=>y%x?[]:[i]);
 return [Math.max(...I.map(i=>Math.ceil(-y/a[i]*d[i]/4))),
   Math.min(...I.map(i=>Math.ceil(y/a[i]*(48-d[i])/4)-1))];
}
const E=803149n;
function sf(x){
 let r=1n;
 for(let p=2n;p*p<=x;p+=p===2n?1n:2n){
  let odd=false;
  while(x%p===0n){odd=!odd;x/=p}
  if(odd)r*=p;
 }
 return r*x;
}

for(const [y,target] of [[7316,15],[7544,0],[7708,0]]){
 const l=BigInt(y)/4n,[lo,hi]=window(y,1227,1229);let above=0;
 for(let c=lo;c<=hi;c++){
  if(!c)continue;
  const b=895n**2n*l-8496n*BigInt(c);
  if(b<=0n||sf(b*l)===1n||sf(b*E*l)===1n||b===E*l)throw Error('excluded branch');
  if(b>E*l)above++;
 }
 if(above!==target)throw Error('positive branch count');
}
```
