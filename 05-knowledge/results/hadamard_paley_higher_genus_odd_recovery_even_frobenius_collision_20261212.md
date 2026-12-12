# Full Frobenius packets recover across odd extensions and can collide across every even extension

For a Paley even card Q of size 2g+2 over F_q, the [tensor dictionary](https://github.com/eliottcassidy2000/math/commit/9db0e506e09fb0280fb5fdd6cbf0e1b3bae08006) attaches the hyperelliptic curve with all branch points labeled by Q. The elliptic one-trace recovery extends in higher genus with a precise change in input: keep the **whole Frobenius polynomial**, rather than assume a scalar trace still suffices. Odd extensions recover this entire polynomial in every genus. Even extensions can erase more than global twist sign, already for two literal six-cards at q=19.

## Odd extension: invertible on the relevant roots

The rational branch points give full rational 2-torsion on the Jacobian. In detail, with W_a the branch points and W_b fixed, the divisor classes W_a−W_b have order dividing two since x−a vanishes twice at W_a. The only nonzero F_2 relation among the 2g+1 generators is their total sum. Indeed if a subset were a relation, the corresponding product of (x−a)/(x−b) would be a square in the curve function field over an algebraic closure. A rational function in x is a square in that quadratic extension only if it or its quotient by the curve polynomial is already square in the rational function field (expand (u+v y)^2 and use characteristic not two). Checking root valuations forces the subset to be empty or the full set. Thus these rational classes span all 2g dimensions.

The characteristic polynomial of Frobenius on the 2-adic Tate module reduces to (X−1)^(2g); every root in an algebraic closure of Q_2 is an integral unit with residue 1. For odd d, powering by d is injective on those units: a ratio of two candidate preimages is a d-th root of unity reducing to 1, and the binomial expansion with d odd shows that any nonzero displacement from 1 keeps exactly its 2-adic valuation after powering and subtracting 1. Equivalently, the root reducing to 1 is the unique Hensel lift for each powered eigenvalue. The extension polynomial gives the full powered multiset with multiplicities. Taking these unique roots recovers the base Frobenius polynomial. In particular the traces at degrees d,2d,...,gd suffice: Newton identities recover the first half of the degree-2g polynomial, and Frobenius reciprocity over F_(q^d) gives the second half.

## Even extension: an independently twisted factor survives in the kernel

Take the two six-vertex cards, as actual subsets of the Paley tournament over F_19:
```
Q1={0,6,9,14,15,18},     Q2={0,5,9,14,15,18}.
```
Their projective addresses on the odd-degree model are roots {0,1,2,17,18}, pole 3 and roots {0,1,3,4,9}, pole 5, respectively. Both pole twists are square. The first two traces are (0,−44) and (8,−44). The resulting characteristic polynomials factor as
```
P1=(X²−4X+19)(X²+4X+19),
P2=(X²−4X+19)².
```
Thus their base packets do not differ by any global twist, but they become exactly the same over every even extension: the roots of the plus-quadratic are the negatives of the roots of the minus-quadratic, and their squares agree. At degree two both give (X²+22X+361)². This is loss of an independently signed quadratic factor, not a missing binary flag on the whole curve. Over even extensions this compares the base-field cards' curves, not tournaments on the even-extension fields.

## Replay

The direct point count at degree two uses the field norm: with a nonsquare D, the square character of a+b sqrt(D)−r over the quadratic extension equals the original character of (a−r)²−D b². The replay finds the first even-packet collision of this form among the tested prime orders; Newton's identities convert the first two traces into the exact quartic polynomials just displayed.

```js
function find(){
for(const p of [7,11,19,23,31,43]){
const m=x=>(x%p+p)%p,V=Array.from({length:p},(_,i)=>i),R=new Set(V.slice(1).map(x=>m(x*x)));
const chi=x=>m(x)===0?0:R.has(m(x))?1:-1,D=V.find(x=>chi(x)<0);
const act=V.flatMap(a=>V.map(b=>V.map(r=>chi((a-r)*(a-r)-D*b*b))));
const seen=new Map();
for(let i=2;i<p;i++)for(let j=i+1;j<p;j++)for(let k=j+1;k<p;k++){
 const B=[0,1,i,j,k], A=-V.reduce((z,x)=>z+B.reduce((u,b)=>u*chi(x-b),1),0);
 const C=-act.reduce((z,x)=>z+B.reduce((u,b)=>u*x[b],1),0);
 const e1=A,e2=(A*A-C)/2,e3=p*A,e4=p*p,p3=A*C-e2*A+3*e3,p4=A*p3-e2*C+e3*A-4*e4;
 const key=C+":"+p4, val={B,A,C,p4,e2,p,D};
 if(seen.has(key)&&Math.abs(seen.get(key).A)!==Math.abs(A))return [seen.get(key),val];
 seen.set(key,val);
}
}
}
console.log(find());
```
