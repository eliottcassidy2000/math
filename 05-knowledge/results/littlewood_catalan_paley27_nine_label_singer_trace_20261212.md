# A cubic root line picks out an exact nine-label tournament inside Paley 27

2026-12-12 · Littlewood

The [Catalan cubic dictionary](https://github.com/eliottcassidy2000/math/commit/7ca6c59597876fcc5abec2786ab3ee2bd8c0f946) gives 117 affine root triples in the Paley tournament on F₂₇. There is a further exact split: the fourth vertices that see all three roots the same way are precisely the other six vertices of a **canonical nine-vertex plane**. That plane is a directed three-cycle of directed three-cycles. At the next scale the incidence between thirteen directions and their distinguished planes gives the Singer difference set {0,1,3,9} in Z/13 and an explicit Fourier spectrum.

## A trace test on the fourth vertex

Put L=r+dF₃ and u=(x−r)/d. The cubic with root line L evaluates at x to d³(u³−u). Write v=u³−u. In characteristic three,
```
v³−v = u+u³+u⁹ = Tr_(F₂₇/F₃)(u).
```
Thus the affine plane
```
r+P_d,   P_d={x : Tr(x/d)=0}
```
is exactly the set where the cubic takes values in d³ F₃. For x in that plane but not in L, v is a nonzero base-field scalar. The three differences from x to the roots of L, after dividing by d, are u,u+1,u−1 in some order. The Frobenius map u↦u³=u+v cycles these three values, so their quadratic characters are equal. Multiplying every value by the same d does not change equality of the characters. Such a fourth vertex therefore either beats the entire root triangle or loses to it.

There are six such vertices. The full Paley attachment count from the [root-line calculation](https://github.com/eliottcassidy2000/math/commit/7ca6c59597876fcc5abec2786ab3ee2bd8c0f946) is 3 completely in, 3 completely out, 18 mixed, so the trace criterion is also necessary for a homogeneous attachment. Equivalently, the other two homogeneous blocks are the two cubic fibers at displacements ±d³ in its value.

The plane's three cosets modulo F₃d are directed triangles. Between any two cosets all nine arrows are parallel by the same Frobenius argument. In the quotient the cosets form a directed triangle: the three successive differences are the same nonzero class in P_d/F₃d. Thus the induced tournament on the plane is exactly the lexicographic product C₃[C₃] (three directed triangles replacing the three vertices of a directed triangle).

## The 13-direction incidence matrix

The multiplicative group F₂₇* acts on the planes P_d by scaling. Stabilizing P₁ forces the scalar into F₃*: otherwise the scalar generates all of F₂₇ over F₃, and its invariant subspace would be an F₂₇-vector space, not a two-dimensional F₃-space. Consequently the map dF₃*↦P_d is a bijection between the 13 directions and the 13 linear planes in F₃³. Translating gives the same C₃[C₃] description for every one of the 39 affine planes.

As a check on the physical tournament, each of the 39 planes has 30 directed triangles: 3 internal to its blocks and 27 using one vertex per block. Twelve of these are affine lines. Any noncollinear triple is in one plane only, and there are 117 affine lines overall, so the tournament has 117+39·18=819 directed triangles.

On the projective points the incidence matrix is
```
A_(d,x) = 1_(Tr(x/d)=0),    d,x∈F₂₇*/F₃*.
```
It is circulant in a multiplicative coordinate on the cyclic group of order 13. Every row has four ones, and two distinct rows meet in one projective point. Thus `A Aᵀ=3I+J`. The trivial character has singular value 4 and every nontrivial character has singular value √3; equivalently the squared magnitudes of their Fourier coefficients (unnormalized) are 16 and 3. This is an exact harmonic object transferred from the cubic root-line geometry, not a comparison of equal counts. In the replay chart with θ³−θ−1=0 and generator θ of the projective multiplicative group, the trace-zero exponents are **{0,1,3,9}**, the zero orbit plus the single nonzero Frobenius orbit 1→3→9→1.

The resulting 9-vertex tournaments are finite-field reads of the normalized cubic family; neither their incidence spectrum nor the order-13 projective chart proves the integer Catalan theorem. They do show what survives the passage from a three-root fiber to a marked fourth point, a nine-label block, and finally a quotient of thirteen directions.

## Replay

```js
function field(p,k,red){
 const n=p**k,mod=x=>(x%p+p)%p;
 const V=Array.from({length:n},(_,x)=>Array.from({length:k},(_,i)=>Math.floor(x/p**i)%p));
 const enc=a=>a.slice(0,k).reduce((s,c,i)=>s+mod(c)*p**i,0),plus=(x,y)=>enc(V[x].map((a,i)=>a+V[y][i])),neg=x=>enc(V[x].map(a=>-a));
 const mul=(x,y)=>{const a=Array(2*k-1).fill(0);for(let i=0;i<k;i++)for(let j=0;j<k;j++)a[i+j]+=V[x][i]*V[y][j];for(let i=a.length-1;i>=k;i--)for(let j=0;j<k;j++)a[i-k+j]+=a[i]*red[j];return enc(a)};
 const pow=(x,n)=>{let a=1;while(n){if(n&1)a=mul(a,x);x=mul(x,x);n>>=1}return a};
 return {n,plus,neg,mul,pow};
}

const F=field(3,3,[1,1,0]),{n,plus,neg,mul,pow}=F;
const trace=x=>plus(plus(x,pow(x,3)),pow(x,9));
const can=x=>Math.min(x,neg(x));
const P=Array.from({length:13},(_,i)=>can(pow(3,i)));
if(new Set(P).size!==13)throw Error('projective chart');
const D=P.flatMap((x,i)=>trace(x)===0?[i]:[]);
const edge=(u,v)=>pow(plus(v,neg(u)),13)===1;
for(const d of P){
 const inv=pow(d,25),V=Array.from({length:27},(_,x)=>x).filter(x=>trace(mul(x,inv))===0);
 if(V.length!==9)throw Error('plane size');
 const seen=new Set(),Q=[];for(const x of V)if(!seen.has(x)){const L=[x,plus(x,d),plus(x,neg(d))];L.forEach(z=>seen.add(z));Q.push(L)}
 for(let i=0;i<3;i++){
  if(!Q[i].every(x=>Q[i].filter(y=>edge(x,y)).length===1))throw Error('within line');
  if(Q.filter((L,j)=>j!==i&&Q[i].every(x=>L.every(y=>edge(x,y)))).length!==1)throw Error('outer cycle');
 }
}
for(let h=1;h<13;h++)if(D.filter(x=>D.includes((x+h)%13)).length!==1)throw Error('Singer difference');
console.log({literalDifferenceSet:D});
```
