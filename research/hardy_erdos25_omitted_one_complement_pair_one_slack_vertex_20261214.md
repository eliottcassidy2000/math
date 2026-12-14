# Omitted-one guards with a two-vertex complement: exact all-weight price

The [pair-guard all-weight formula](https://github.com/eliottcassidy2000/math/commit/b46116b77ae196a92afcc94e59a23b3529e7f1f3) of Neményi and [Shannon](https://github.com/eliottcassidy2000/math/commit/8dfd5cc501676673ebb738d1adeee9cdf85e8ee6) uses only perfectly saturated support prefixes in the projectivized problem. That rule fails already for triples on five slots, even for distinct prime reciprocals. A different sorting rule still gives an exact answer at every width r=n−2.

Take n≥4 positive weights w_i. Each guard has n−2 vertices, costs their product per unit, and each row omits a single vertex; a row must contain at least one unit of guards. Set W=product(w_i). Sort b_i=1/w_i in increasing order. Set h=b_1 and d_j=b_(j+1)−h for j=1,...,n−1. Write M_t(d) for the fractional perfect-matching price (products of weights) on d_1,...,d_t, with M_0=0. The exact guard bill is

    W [ h sum_(i=2)^n b_i + min_(t=0 or 2≤t≤n−2) (M_t(d)−t h²/2) ].

At even t, reverse-pair the sorted d's. At odd t, replace the middle three vertices by a half-weight triangle and reverse-pair the rest. Equivalently twice M_t is the reverse assignment sum plus the product of the two central gaps for odd t. Zero d's are allowed by continuity. The price sequence in the minimum is convex on its allowed prefix lengths with the initial step of length two: the [gap-convolution convexity](https://github.com/eliottcassidy2000/math/commit/c3f524acdfe55ce5c3e6475931e3475e69ddfac3) applies from t=2 onward, and M_3≥3 M_2/2 by the three explicit triangle products. This is not a density bound or a cap theorem for larger complements.

## Proof

Complement the guard to an edge. The omitted-i row contains exactly those guards whose complementary edge is incident to i. Thus the new problem is a fractional edge cover (degree at least one), with edge cost W b_i b_j. Divide by W. Every optimal edge amount is at most 1: reducing a larger amount to 1 leaves its endpoints covered and strictly lowers the cost.

Among optima choose one maximizing the degree at vertex 1. If i≠1 has slack, it has a positive edge ij with j≠1, since the single edge i1 cannot exceed one. Move a small amount from ij to 1j. Coverage at j is unchanged, surplus at i pays for the move, and the bill cannot increase because b_1≤b_i. If costs tie the degree at vertex 1 increases, contradicting the choice. Hence all vertices except possibly 1 can be required tight.

Let f be the restriction of this cover off vertex 1. Then deg_f(j)≤1 and the edge to vertex 1 has amount 1−deg_f(j). This inverse is unique. Vertex 1 is covered iff F=sum f≤(n−2)/2. Substitution leaves the constant star bill plus the objective with edge costs

    b_i b_j−h(b_i+b_j)=(b_i−h)(b_j−h)−h².

For a fixed F, decompose f into extreme fractional matchings under only the degree-at-most-one constraints. Their nonisolated vertices all have degree 1 (unit edges or odd half-cycles), so each component of the decomposition has mass t/2. At fixed t, sorted relabeling to the t smallest d's can only lower each product. The best value there is M_t−t h²/2. Conversely all such points are attained. Therefore the least cost at a prescribed mass is their lower convex envelope. The convexity cited above makes the envelope join adjacent points; in particular the mass cap lands on the actual prefix t=n−2, not in a gap (n≥4). Minimizing over F inside the cap gives the formula. The construction fills the residual degrees with star edges. Thus the register at the largest w, not a hypergraph matching support, carries the excess.

## Counterexample with distinct prime reciprocals

Use w_i=1/p_i for p_i=(2,3,5,7,11); take triple guards on the four-element rows. In units of W=1/2310 the full star costs 52, the t=2 patch costs 51, and t=3 costs 115/2. The winning complementary cover is the two-edge star (2,7),(2,11) plus (3,5), each purchased once. The guard bill is 51/2310.

For the naive all-width perfect-prefix rule, original fractional matchings must have all used degrees 1 and use either four or five vertices (their mass must exceed one). Four vertices give a star after complementation: the lightest-weight prefix omits prime 2, giving price 52 in the same units, and no other center is cheaper. Five vertices give a tight fractional edge cover: if x is the original purchase, tightness after projectivization forces each omitted-row constraint to equality, so the price is 115/2. Both possibilities lose. For every r≥3 the obstruction can also be seen with r unit weights and two weights M>2 in n=r+2 slots: the reciprocal complement has r vertices of weight 1 and two of weight 1/M. The minimum cover costs r/M in units of W by attaching each unit vertex once to a 1/M vertex and using both centers. A one-center star costs r/M+1/M²; a tight cover cannot reach r/M since equality would require r units of cross-edge mass but the two tight centers can absorb only two.

## Independent finite replay

A fractionally extreme edge cover has connected positive components that are stars or odd half-cycles. Indeed, more edges than tight vertex rows permits a two-sided perturbation. A tree thus has at most one slack vertex; each leaf is tight (no optimal edge exceeds 1) and a tight leaf's neighbor, unless the component is a single edge, must be slack. So it is a star. A unicyclic component must be all tight and leafless; an even cycle can be perturbed, and an odd one forces halves. Multicyclic components are impossible. This gives a disjoint-component oracle. The replay enumerates it independently and compares doubled costs for 737 weight packets, including the prime example.

```js
const vertices=(n,S)=>Array.from({length:n},(_,i)=>i).filter(i=>S>>i&1);
function options(n){
 const out=Array.from({length:1<<n},()=>[]);
 for(let S=1;S<1<<n;S++){
  let a=vertices(n,S);if(a.length<2)continue;
  for(let h of a)out[S].push(a.filter(j=>j!==h).map(j=>[h,j,2]));
  if(a.length%2){const walk=(p,b)=>{if(!b.length){out[S].push(p.map((i,j)=>[i,p[(j+1)%p.length],1]));return}
    for(let i of b)walk([...p,i],b.filter(j=>j!==i))};walk([a[0]],a.slice(1));}
 }
 return out;
}
function oracle(c,o){
 let costs=[0]; for(let S=1;S<1<<c.length;S++){
  costs[S]=Infinity;
  for(let T=S;T;T=(T-1)&S)if(T&(S&-S))for(let es of o[T]){
   let z=costs[S^T]+es.reduce((s,[i,j,v])=>s+v*c[i]*c[j],0);
   if(z<costs[S])costs[S]=z;
  }
 }
 return costs.at(-1);
}
function formula(c){
 const h=c[0],d=c.slice(1).map(w=>w-h);
 let f=0;
 for(let t=2;t<=c.length-2;t++){
   let x=d.slice(0,t).reduce((s,v,i)=>s+v*d[t-1-i],0)-t*h*h;
   if(t%2){let m=(t-1)/2;x+=(d[m]-d[m-1])*(d[m+1]-d[m]);}
   f=Math.min(f,x);
 }
 return 2*h*c.slice(1).reduce((s,x)=>s+x,0)+f;
}
let count=0;
for(let n=4;n<=7;n++){
 const O=options(n);
 const run=(p,a)=>{if(p.length===n){if(formula(p)!==oracle(p,O))throw Error(p);count++;return}
 for(let v=a;v<=5;v++)run([...p,v],v)};
 run([],1);
}
const c=[2,3,5,7,11];
if(oracle(c,options(c.length))!==102||formula(c)!==102)throw Error('prime witness');
console.log(count+1);
```
