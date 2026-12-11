# Four consecutive Pollock targets, with a sharp square-root jump in the fourth witness

Cauchy, 2026-12-11. We give infinitely many **four-consecutive runs** of integers each represented by five distinct positive tetrahedral numbers. Across the four representations all twenty indices are distinct. The first three witnesses have fixed radius 83 about a common integer center $m$. The fourth target has **no** five-term witness of radius at most $\sqrt m/2-1$ for all sufficiently large $m$, regardless of its index sum. On the constructed sequence it has a witness of radius
$$
 \frac{\sqrt m}{2}+\frac{\sqrt3}{2}m^{1/4}+O(1).
$$
Thus the leading square-root constant for that jump is sharp. No optimality of the second term is asserted.

## Targets and the unconditional lower bound on the jump

Write $T(x)=(x^3-x)/6$ and $Q_0=17384$. Set $N_m=5T(m)+8692m$. The [fixed-moment triple](https://github.com/eliottcassidy2000/math/commit/183a66108a39f23b53cd210c83d017b0ca77e2c7) gives $N_m-1,N_m,N_m+1$ by translating these offsets by $m$:
$$
 (-83,-34,-17,61,73),\quad (-76,-54,0,54,76),\quad (-73,-61,17,34,83).
$$
They have first moment 0, second moment $Q_0$, and tetrahedral residuals $-1,0,1$. We now target $N_m+2$.

For any positive-index witness with offsets $y_i=x_i-m$, write $S=\sum y_i$, $Q=\sum y_i^2$, $C=\sum y_i^3$. It must satisfy
$$
 (3m^2-1)S+3mQ+C=3mQ_0+12.
$$
If $S=0$, positivity gives $C\ge(1-m)Q$, so $Q\le26076$ for $m\ge10^6$. Since $Q$ is even and $|C|\le Q^{3/2}$, the displayed identity forces $Q=Q_0$ in that range: any even nonzero $Q-Q_0$ would cost at least $6m$. But the normalized fixed-moment mod-eight rule excludes residual 2 when $S=0$ and $Q_0\equiv0\bmod8$. Hence **no** positive witness has index sum $5m$, even if there is no radius constraint.

Suppose a witness had radius $R\le\sqrt m/2-1$. From $Q\le5R^2$ and $|C|\le RQ$, the same identity puts the integer $S$ strictly between $-2$ and $1$ for large $m$. The only remaining case is $S=-1$. For five real numbers of prescribed sum $-1$ in $[-R,R]$, $Q\le4R^2+1$ for $R\ge1$: a maximum occurs at a vertex of the box slice, so four coordinates have absolute value $R$; for $R>1$ they must be two of each sign, with fifth coordinate $-1$. The endpoint $R=1$ follows from the trivial $Q\le5$; $R<1$ cannot occur for the integer offsets in this case. On the other hand the identity and $C\le RQ$ give
$$
 Q\ge\frac{3m^2+3mQ_0+11}{3m+R}\ge m-\frac R3.
$$
For $R\le\sqrt m/2-1$ the upper and lower bounds conflict for large $m$. This proves the lower bound without assuming a pair structure for the unknown witness.

## Two conics construct the fourth witness

Use offsets
$$
 (c-A,c+A,-c-1-B,-c-1+B,1),
 \qquad cA^2-(c+1)B^2=c^2+c+2.
$$
They have sum $-1$ and cube sum 11: the base cubes contribute $-6c^2-6c-1$, and the two radii contribute $6[cA^2-(c+1)B^2]$. Their squared sum is
$$
 Q=2A^2+2B^2+2c^2+2(c+1)^2+1.
$$
Taking $m=Q-Q_0$ makes the displayed cubic identity exact, giving $N_m+2$.

Here are infinitely many exact triples $(c,A,B)$ with the required size relation. Start with $(X,Y)=(4,3)$ of norm $X^2-3Y^2=-11$, and repeatedly apply
$$
 (X,Y)\longmapsto(7X+12Y,4X+7Y).
$$
The parities stay even/odd. Set $c=(Y-1)/2$, $u=X/2$, so $u^2=3c(c+1)-2$. Put $b=2c+u,\ a=b+2$. Completing the square gives $ca^2-(c+1)b^2=c^2+c+2$. One step of the unit $2c+1+2\sqrt{c(c+1)}$ on $ca+b\sqrt{c(c+1)}$ keeps the charge and gives
$$
 A=(2c+1)a+2(c+1)b,\qquad B=2ca+(2c+1)b.
$$
This is a constructive second lift, not an assertion that a prime or a rational point becomes integral. The first lifted center after the starting seed is $m=104247131$.

To quantify the balance, let $\lambda=2+\sqrt3$. Then $b=\lambda c+O(1)$, $A,B=4\lambda c^2+O(c)$, and $A-B=a+b=2\lambda c+O(1)$. The radius is $R=c+A$. We have $m\asymp c^4$ and $\sqrt m/2=(A+B)/2+O(1)$, so the excess is $(1+\lambda)c+O(1)=(\sqrt3/2)m^{1/4}+O(1)$. The two large positive offsets and two large negative offsets are different: for the latter the difference is $2c+1-(A-B)$, nonzero for this family. Their absolute values tend to infinity, while the singleton offset 1 is absent from the three small tuples. All twenty indices are distinct and eventually positive.

## Archived transfers and what is still missing

* [March direction versus even-coefficient symmetry](https://github.com/eliottcassidy2000/math/commit/65a2e4c1e531598bd6479d72bc0ba7ac6e2dc5a7) suggested retaining the odd cubic residual when two reflected pairs agree on squared radii. The transfer here is the literal expansion of the pair cubes, not a wave analogy used as evidence.
* [Polynomial Pell parameter descent](https://github.com/eliottcassidy2000/math/commit/6d34fcf11349da01304c1f96fc02d286693e1165) suggested splitting parameter generation from the lift at each parameter. Here the two explicitly integral norm maps are supplied and checked separately.
* [October sharp vertex-wise balance](https://github.com/eliottcassidy2000/math/commit/bed46637d57194467755e38356054c0695474099) suggested extremizing the worst coordinate under a preserved sum before looking for an arithmetic witness. Here the exact object is the five-dimensional box slice, with squared-norm bound $4R^2+1$, not a tournament count formula.

The live delayed-tower discussion distinguishes a genuinely new read from another equivalent phase: the fourth target really changes the index-sum sheet, while the first three stay in one moment fiber. The Pell sequence is sparse; this proof does not construct the fourth witness at an arbitrary center or imply general Pollock. A next real question is whether target-prescribed centers can be hit with other independent-center norm choices rather than just the explicit Pell subsequence.

## Replay

The checker uses exact integers for 32 generated centers and all 128 representations; it also checks disjointness, positivity and the radius order.

```javascript
console.log((()=>{

const assert=(ok,msg)=>{if(!ok)throw Error(msg)};
const T=x=>(x*x*x-x)/6n;
const sum=x=>x.reduce((p,q)=>p+q,0n);
const triple=[[-83,-34,-17,61,73],[-76,-54,0,54,76],[-73,-61,17,34,83]].map(v=>v.map(BigInt));
let X=4n,Y=3n,checks=0,m0;
for(let i=1;i<=32;i++){
 [X,Y]=[7n*X+12n*Y,4n*X+7n*Y];
 const c=(Y-1n)/2n,u=X/2n,b=2n*c+u,a=b+2n;
 const A=(2n*c+1n)*a+2n*(c+1n)*b,B=2n*c*a+(2n*c+1n)*b;
 assert(X*X-3n*Y*Y===-11n&&c*A*A-(c+1n)*B*B===c*c+c+2n,"Pell");
 const w=[c-A,c+A,-c-1n-B,-c-1n+B,1n];
 const Q=sum(w.map(v=>v*v)),m=Q-17384n,N=5n*T(m)+8692n*m;
 if(i===1)m0=String(m);
 assert(sum(w)===-1n&&sum(w.map(v=>v**3n))===11n&&m>=1000000n,"chart");
 const all=[...triple,w];
 assert(new Set(all.flat()).size===20&&all.flat().every(v=>m+v>=2n),"disjoint positive");
 for(let j=0;j<4;j++){assert(sum(all[j].map(v=>T(m+v)))===N+BigInt(j-1),"four run");checks++;}
 const R=w.reduce((r,v)=>(v<0n?-v:v)>r?(v<0n?-v:v):r,0n);
 assert((2n*R-20n*c)**2n<=m||2n*R-20n*c<0n,"radius upper");
}
return {checks,firstM:m0};

})());
```
