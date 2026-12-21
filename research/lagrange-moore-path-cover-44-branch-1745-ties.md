# Path reparenting yields 1,745 positive ties at depth six

Conditional on a degree-57 Moore graph, the far endpoint has a **1,745-tie** positive-distance certificate at dyadic depth six. This realizes the team’s path-cover proposal and gets past the [one-child-per-pin capacity barrier](https://github.com/eliottcassidy2000/math/blob/5b87533c2ba21eb1830acb4d0d340e6cd8571471/research/lagrange-moore-pruning-41-shore-capacity-barrier.md). An entire exterior shore is left untouched. The 1,730 lower bound remains separate.

## Thirteen complementary shores leave at most three lost modes

Use the exact sixth-upper and seventh-lower trace estimates from [Shannon's moment proof](https://github.com/eliottcassidy2000/math/blob/a3a848935a4d44d63f6c58b891ac3b477e0da648/research/shannon-moore-seventh-moment-1754-ties.md), now with b=13 sampled exterior shores. On their centered space the nonnegative filter
```
(7−x)(1000x³+612x²−18300x−3809)²
```
gives an expected trace-to-value ratio at −8 at most
```
7231371222020086873892160 / 2179826669709453294129600 < 4.
```
Its coefficient of degree six is positive and the leading coefficient is negative, as needed for those moment inequalities. Hence some 13-shore complement has l≤3 supported −8 modes. The 44-shore bank has k=1672−55·13+l=957+l supported +7 modes. Choose any coordinate basis of k pins. Relative to the deleted columns, each pin has zero projector column: the dual +7 vector supported in the bank writes its pin column as a combination of deleted columns. The projection is injective on the deleted coordinate space by the same basis argument.

## Match one child per path, not per pin

Cover the induced graph on the pins by a minimum number of vertex-disjoint paths, allowing singleton paths. Endpoints of different paths cannot be adjacent, since such an edge could concatenate the two paths and reduce their number. Choosing one designated endpoint of every path therefore gives an independent set. The entire 44-shore graph is 43-regular on 2464 vertices, with smallest eigenvalue at least −8 (as a principal compression). The Hoffman bound makes the number of designated endpoints at most floor(2464·8/51)=386. No independence bound on the full set of pins is needed.

Reserve one of the 13 exterior shores. From any s designated endpoints, the [centered norm estimate](https://github.com/eliottcassidy2000/math/blob/3616d2f00aaa9093bf1fb98dbfd38c0781d4825e/research/gauss-moore-rado-41-shores-1759-ties.md) gives at least
```
144s / [225/4 + (12−(225/4)/44)s/56]
```
neighbors in the twelve usable exterior shores. For s≤386 the denominator is less than 144, so ordinary Hall gives distinct exterior children for every designated endpoint.

## All cuts survive along the longer paths

Keep only the original parent link at the opposite endpoint of each pin path and use the path edges to run to its child-matched designated endpoint. Detach each matched exterior child from its former center and attach it at that designated endpoint. Singleton paths use their one pin as both endpoints. The result is a tree on the same retained labels.

The singleton cut of any exterior leaf has nonzero projection modulo the deleted columns, by evaluating its purported kernel lift at the root and then its original branch center. Every downward pin-path cut is a tail of pins together with its one exterior child, so it has precisely the same projected cut as that child modulo the deleted columns. Every center cut has the original projected indicator −7p_b−p_o, plus the moved exterior leaves with their signs, modulo the deleted columns; all moved pin terms are invisible. At the root, the coordinate lift of this expression forces zero mean if it is in the projector kernel. For b other than the reserved center, the untouched reserve center then sees only the nonzero root coefficient, a contradiction. For the reserve's own cut no exterior leaf is moved into or out of it and any other exterior center gives the same contradiction.

The projected tree edge relations span the +7 affine kernel because the deleted projector columns remain independent. A rational −8 flow vanishing on the deleted set can now avoid every cut hyperplane. Orient each tree edge along this flow and use the absolute values as positive proof weights in the common-displacement ties. All tree edges are actual graph edges, so their endpoint relation has mass 63, leaving the spare share at denominator 64. The tie count is
```
3249−44·56+k = 1742+l ≤ 1745.
```
This avoids both the singleton-flow obstruction and the child-capacity limit, without assuming connectivity of the bank or availability of a single spanning pin path.

## Exact integer moment certificate

```js
const b=13n,d=b-1n,n=56n*b;
const fall=(s,k)=>{let r=1n;for(let i=0n;i<k;i++)r*=s-i;return r};
const den=fall(57n,7n),P=k=>fall(b,BigInt(k))*(den/fall(57n,BigInt(k)));
const C6=2389839760n,T1=135181200n,T2=2457840n,C5=53089344n,C7=108643550400n,T7=57n*1540n*56n*2916n,TT7=57n*1540n*56n*108n;
let e6=C6*P(6)+T1*(P(5)-P(6))+T2*(P(4)-2n*P(5)+P(6))+T2/3n*(P(3)-3n*P(4)+3n*P(5)-P(6));
let e7=C7*P(7)+T7*(P(6)-P(7))+TT7*(P(5)-2n*P(6)+P(7));
let raw=[n*den,0n,n*d*den,0n,n*d*(2n*d-1n)*den,10n*C5*P(5),n*(5n*d**3n-6n*d*d+2n*d)*den+12n*e6,14n*e7+70n*(d-1n)*C5*P(5)];
let M=raw.map((x,i)=>x-(d**BigInt(i)+(b-1n)*(-1n)**BigInt(i))*den),q=[-3809n,-18300n,612n,1000n];
let num=0n;for(let i=0;i<4;i++)for(let j=0;j<4;j++)num+=q[i]*q[j]*(7n*M[i+j]-M[i+j+1]);
let v=q.reduce((a,x,i)=>a+x*(-8n)**BigInt(i),0n);
if(num/(15n*v*v*den)!==3n)throw Error("pin count");
```
