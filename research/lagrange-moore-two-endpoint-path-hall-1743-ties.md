# Two-endpoint Hall matching gives 1,743 depth-six Moore ties

Conditional on a degree-57 Moore graph, the far endpoint has a **1743-tie** positive-distance certificate at dyadic depth six. It improves the [44-shore path-cover construction](https://github.com/eliottcassidy2000/math/blob/cf1746622a9330bbee84e2d934497f8574cf35b7/research/lagrange-moore-path-cover-44-branch-1745-ties.md) by using 45 shores, while still reserving an entire exterior shore. The lower bound 1730 is not reached.

Apply the [sixth-upper, seventh-lower branch moments](https://github.com/eliottcassidy2000/math/blob/a3a848935a4d44d63f6c58b891ac3b477e0da648/research/shannon-moore-seventh-moment-1754-ties.md) to 12 exterior shores. The nonnegative filter (7−x)(1000x³+555x²−17115x−3235)² gives expected trace ratio at most
```
5290992162030127845600000 / 2348707517119813089240000 < 3.
```
Its x⁶ coefficient is positive and x⁷ coefficient negative. Some 12-shore complement therefore has l≤2 hidden −8 modes. Its 45-shore pruning bank has k=1672−55·12+l=1012+l supported +7 modes. Choose any pin basis and a minimum cover of its vertices by paths; among those covers minimize the number of singleton paths.

## The cover cannot have too many singletons

Let p be the number of paths and s the singleton count. Endpoints in different paths are nonadjacent by minimality, so choosing one endpoint per path gives an independent set. The 45-shore graph has order 2520, degree 44 and smallest eigenvalue at least −8. Hoffman's bound gives p≤387.

No singleton can be adjacent to a vertex on a path of at least four vertices. If it meets an endpoint, concatenate and lower p. If it meets an internal vertex v, split that path at v, append the singleton to the subpath containing v, and choose the other subpath to have length at least two vertices. This keeps p fixed and removes a singleton. Thus the s singletons are anticomplete to the set of vertices on paths of length at least four vertices. That set has size t≥k−s−3(p−s)≥1012−3p+2s.

If s≥369 then t≥589. For anticomplete disjoint sets of sizes s,t the centered spectral estimate for A+I/2 (constant eigenvalue 57.5, centered norm 7.5) gives
```
57.5² s t ≤ 7.5² (3250−s)(3250−t).
```
At (369,589) the inequality already fails, and increasing either size only makes it worse. Therefore s≤368.

## Hall by allowing either endpoint of a path

Reserve one of the twelve exterior shores. For a set of r paths, use the union of both endpoints (only one for a singleton). Its size is at least u=max(r,2r−368). On the eleven available child shores the centered [neighbor estimate](https://github.com/eliottcassidy2000/math/blob/3616d2f00aaa9093bf1fb98dbfd38c0781d4825e/research/gauss-moore-rado-41-shores-1759-ties.md) is
```
g(u)=121u / [225/4 + (11−(225/4)/45)u/56].
```
For r≤371, g(r)≥r. For 372≤r≤387, g(2r−368)≥r: the function on the left minus r is concave and is positive at both endpoints, since g(376)>373 and g(406)>387. Hence Hall matches each path to a distinct exterior leaf adjacent to one of its endpoints. Use that endpoint for the child and attach the other endpoint of the path to its original parent center.

The previous path-cover proof applies without change to the cuts: every partial path carries the same child’s nonzero projection, moved pins vanish modulo the deleted span, and the reserved exterior center rules out a vanishing center cut. The tree has
```
3249−45·56+k = 1741+l ≤ 1743
```
edges. Its rational signed flow certifies the mass-63 edge ties with one spare share at denominator 64. No existence claim is made.

## Exact moment replay
```js
const b=12n,d=b-1n,n=56n*b;
const fall=(s,k)=>{let r=1n;for(let i=0n;i<k;i++)r*=s-i;return r};
const den=fall(57n,7n),P=k=>fall(b,BigInt(k))*(den/fall(57n,BigInt(k)));
const C6=2389839760n,T1=135181200n,T2=2457840n,C5=53089344n,C7=108643550400n,T7=57n*1540n*56n*2916n,TT7=57n*1540n*56n*108n;
let e6=C6*P(6)+T1*(P(5)-P(6))+T2*(P(4)-2n*P(5)+P(6))+T2/3n*(P(3)-3n*P(4)+3n*P(5)-P(6));
let e7=C7*P(7)+T7*(P(6)-P(7))+TT7*(P(5)-2n*P(6)+P(7));
let raw=[n*den,0n,n*d*den,0n,n*d*(2n*d-1n)*den,10n*C5*P(5),n*(5n*d**3n-6n*d*d+2n*d)*den+12n*e6,14n*e7+70n*(d-1n)*C5*P(5)];
let M=raw.map((x,i)=>x-(d**BigInt(i)+(b-1n)*(-1n)**BigInt(i))*den),q=[-3235n,-17115n,555n,1000n];
let num=0n;for(let i=0;i<4;i++)for(let j=0;j<4;j++)num+=q[i]*q[j]*(7n*M[i+j]-M[i+j+1]);
let v=q.reduce((a,x,i)=>a+x*(-8n)**BigInt(i),0n);
if(num/(15n*v*v*den)!==2n)throw Error("pin count");
```
