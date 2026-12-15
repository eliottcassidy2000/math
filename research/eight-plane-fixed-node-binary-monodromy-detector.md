# A fixed ordinary node supplies the missing binary reflection locally

The [86|87|88 comparison](https://github.com/eliottcassidy2000/math/blob/2a712e19c0c10257534bffc35ad322ee226aa1f2/research/hodge-eight-plane-mod-two-descent-transgression.md) leaves a symplectic plane T=ker(1+τ)/im(1+τ) with a marked descended line. [Shannon's monodromy test](https://app.slack.com/archives/C0CR5PHT4LR/p1797361001036519) shows fixed **invariant** roots cannot supply its shear. A geometric fixed node instead acts by minus one on its vanishing sphere. Here is an exact local witness on the fixed eight-plane sextic, and a quadratic distinction on the binary plane.

## The unique nonsingular quadratic direction in the binary plane

On V=H²(S,F2) use q(x)=x²/2 mod 2, where the right side uses an integral lift and the even intersection form. This is well defined. It vanishes on P mod 2 because P is twice an even unimodular form; it descends to T. The resulting plane is hyperbolic. Indeed take a symplectic basis over F2, lift it over Z₂, and split off one pair at a time by integral orthogonal projection. A hyperbolic pairing block with q-values a,b on its basis has determinant −1+4ab mod 8. Thus det L≡(−1)^87·(1+4 Arf(q)) mod 8. Since L has negative index 135, det L=−1 and Arf(q)=0. Passing to the quotient by the totally singular norm space preserves Arf: each singular vector can be paired with a vector of pairing one, adjusted by the singular vector to make both singular, and split off.

The descended line is precisely the unique anisotropic line. For y∈H²(Y,F2) with nonzero integral Bockstein, Pontryagin square commutes with pullback and evaluation is multiplied by two, so q(π*y)=〈y²,[Y]〉 mod 2. By the equivariant canonical bundle calculation w₂(Y)=t². Wu and Cartan give 〈y²,[Y]〉=〈y t²,[Y]〉=〈Sq¹(y) t,[Y]〉 since Sq¹(y t) evaluates to zero on the oriented Y. Now Sq¹(y) is the reduction of the nonzero integral Bockstein, which remains nonzero since H³(Y,Z)=Z/2. Duality with the unique nonzero t gives one. In contrast the two isotropic lines are unmarked; their interchange is the sole nontrivial action on T.

## Actual fixed-locus node and local lift

Use the [exact input](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec). Fix X₀=X₁=1, Y=0, and let X₂=b be a root of g(b)=F(1,1,b,0,0,0) reducing to 3 mod 29. It exists over an algebraic number field embedded in Q₂₉: g(3)=0 and g′(3)=18 in F₂₉, so apply Hensel (the equality g(3)=0 in this sentence is only modulo 29). The parameter is [1:1:b²]. In the ambient threefold the local coordinates are Y, because the two net equations implicitly solve X₁,X₂ near nonzero values. With X₀=1 the local equations are
```
X_i² = x_i²(1+Y₀²)−Y_i²,    x₁=1, x₂=b .
```
The residual equation there is F/(1+Y₀²), with the same quadratic part as F since F and its linear part vanish at this point. Direct substitution modulo 29 gives its Hessian
```
[ 0 13 17 ]
[13 22  6 ]      det = 19 mod 29.
[17  6 20 ]
```
The X-plane and Y-plane fixed points over this parameter can be obtained by the four sign choices on (1,b). The respective F-value pairs mod 29 are (0,18),(13,27),(27,1),(12,25). Thus there is exactly one fixed node at this characteristic-zero parameter, and the transverse parameter derivative is nonzero by g′. These calculations concern the fixed locus and say nothing by themselves about other, nonfixed singularities in the same fiber.

The local defining equation is even in Y. In the equivariant holomorphic Morse normal form τ is −I on the three quadratic coordinates: the usual Morse coordinate change may be chosen odd by writing the even function as YᵗA(Y)Y with A(Y) even and taking an analytic matrix square root relative to its invertible constant quadratic form. On the local vanishing S², τ is antipodal, hence degree −1. Wherever this node supplies a separate Picard–Lefschetz factor in nearby smooth-fiber cohomology, its root a has a²=−2, lies in ker N mod 2, and has q(a)=1. Therefore its class is nonzero and exactly the marked anisotropic direction. The reflection interchanges the two isotropic lines. This is the promised *local* shear mechanism; before claiming the character of an actual loop in the fixed net, control other singularities in the same fiber, or show their variation acts trivially on T. In particular this is not a residue certificate.

## Direct modular replay

With src the bytes of instance.rec, the following code computes the first good witness by modular arithmetic, without solving for b over characteristic zero.
```js
const witness = (src)=>{
const names=["X0","X1","X2","Y0","Y1","Y2"];
const F=src.split("F:")[1].split("\nA:")[0].replace(/\s/g,"").match(/[+-]?[^+-]+/g).map(t=>{let [u,v]=t.split("/"), m=u.match(/^[+-]?\d+/),e=names.map(s=>{let i=u.indexOf(s);return i<0?0:(u.slice(i+2).match(/^\*\*(\d+)/)?.[1]??1)*1});return [m?BigInt(m[0]):(u.startsWith("-")?-1n:1n),v?BigInt(v):1n,e]});
for(const p of [7,17,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107]){if(F.some(t=>t[1]%BigInt(p)===0n))continue;
const m=x=>(x%p+p)%p,inv=x=>{for(let j=1;j<p;j++)if(m(x*j)===1)return j;throw x};
const ts=F.map(([u,v,e])=>[m(Number(u%BigInt(p))*inv(Number(v%BigInt(p)))),e]);
function val(x,d=Array(6).fill(0)){let n=0;for(let [c,e] of ts){let t=c;for(let j=0;j<6;j++){if(e[j]<d[j]){t=0;break}for(let k=0;k<d[j];k++)t=m(t*(e[j]-k));for(let k=d[j];k<e[j];k++)t=m(t*x[j]);}n=m(n+t)}return n}
const der=(...ii)=>names.map((_,j)=>ii.filter(i=>i===j).length);
const det=A=>m(A[0][0]*(A[1][1]*A[2][2]-A[1][2]*A[2][1])-A[0][1]*(A[1][0]*A[2][2]-A[1][2]*A[2][0])+A[0][2]*(A[1][0]*A[2][1]-A[1][1]*A[2][0]));
for(let a=1;a<p;a++)for(let b=1;b<p;b++){let x=[1,a,b,0,0,0];if(val(x))continue;let ga=val(x,der(1)),gb=val(x,der(2));if(!ga&&!gb)continue;
let comp=[];for(const i of [1,-1])for(const j of [1,-1]){comp.push([val([1,m(i*a),m(j*b),0,0,0]),val([0,0,0,1,m(i*a),m(j*b)])])}
if(comp.flat().filter(v=>v===0).length!==1)continue;
const H=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>{let z=val(x,der(3+i,3+j));if(i!==j)return z;if(i===0)return m(z+ga*a+gb*b);if(i===1)return m(z-ga*inv(a));return m(z-gb*inv(b));}));
if(det(H))return {p,a,b,ga,gb,comp,H,det:det(H)};
}}};
console.log(witness(src));
```
