# Unpadded depth-one comparison at every stage for inhomogeneous free factors

This finishes the all-stage *free-factor* comparison left open by [the carry envelope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/65878c604093ed46ca8aaaf99f4111990fb95afc/notes/project11-address-dependent-carry-envelope.md) and [Fermat's two-stage result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f540a9ed583843f2abe512cb5340127f87d68455/sources/project11-inhomogeneous-two-stage-unpadded-free-factor-descent.md). Every stage of the relation-free Witt recursion with ordinary head factors has exactly the depth-one vanishing decision, in any number of variables, without homogeneity, without equality of the individual nonnegative τ weights, and **without padding the multiplier budget**. For a filtered split-linear chart in which the factors depend only on the free variables, the same holds on the free chart after the full Witt coordinate change. No claim is made for inhomogeneous pivot-dependent factors.

## The strengthened descent invariant

Let q=p^(n−1), T_i=X_(i,0)^q. A sector address a has a lowest-slot exponent in [0,q) at each i, and actual exponents in all higher slots. Regard a as a positive measure on the finite ordered set of τ weights, putting on τ_i the sum of the standard normalized digit weights of the monomial address on variable i. Its total mass is w(a). For an ordinary head monomial P, put one unit mass at τ_i per appearance of T_i. Write P≼a when for every threshold t the mass of P on weights ≥t is at most the mass of a there. In particular deg P≤w(a) and deg_τ P≤w_τ(a), by the tail sum identity. Equal weights may be grouped.

Let E_j be the ordinary depth-one null filtration with the **original** two output cuts and original multiplier cap k. Let F_j be the higher-depth one. In [the original recursion](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/efefbbd2a8412928ebe6e649964f1e05a4f5bcb9/Integration/Vanishing.lean#L135-L163), F_j is graded by (lowest residues, higher exponents), since the factors have trivial address and the cuts are by monomial weights. The inductive statement is stronger than bare contraction:
```
For every G in F_j, every sector coefficient G_a(T), and every P≼a,
                       P G_a belongs to E_j.
```
The empty monomial satisfies the hypothesis for every address. What makes the induction work is the freedom to trade unused address mass for an ordinary monomial, controlled at **each τ threshold**, not just by total degree and total τ degree.

## The allocation lemma pays for all carries

In a product with old address a and multiplier address b, let c be the resulting address and C the ordinary head carry monomial. There is exact measure equality a+b=c+C: for each variable only the lowest digit wraps, and the resulting head factor takes one weight-one unit at that same τ_i. Thus P≼c gives PC≼a+b. Let N=deg(PC) and separate
```
t = max(0, N−ceil(w(b)))
```
of its cheapest factors (smallest τ) into a divisor L; leave the rest in R. Then deg R≤ceil(w(b)). Moreover L≼a: above any τ threshold the number of retained factors is max(0, #high factors in PC − ceil(w(b))) (or zero if t=0). This is at most the a-tail because the b-tail never exceeds w(b)≤ceil(w(b)). This argument simultaneously works at **all** thresholds, using the same divisor L.

By the inductive invariant the old sector coefficient multiplied by L is a legitimate ordinary old output. The original multiplier sector has ordinary degree at most k−ceil(w(b)), so multiplying it by R still respects k **exactly**. For products of a head factor U_{j,f} with a multiplier of address c there is no carry, and multiplying the multiplier by P still has degree at most k. These are identities of whole polynomial products; no clipping of high monomials or assumption of homogeneity is made. For each branch sum its products first and then use the common new output PG_c, which satisfies both ordinary cuts because P≼c. The old summand itself is handled by induction. This proves the strengthened invariant for all j. It also shows precisely why a naive total-only degree cap seemed to require extra slack: it charged every head factor to the multiplier instead of repartitioning the named product.

The reverse inclusion is the head substitution T_i↦X_(i,0)^q, preserving both cuts and multiplication. At the source's evaluation point the T_i coincide with the corresponding residue coordinates, since raising an F_p element to q fixes it. Every high-depth scalar is a sum of sector monomial values times values of ordinary stage outputs, so it vanishes identically on the stage iff the ordinary stage does. This is equivalence of vanishing, not equality of stage dimensions or of named membership tuples across depths.

For filtered split-affine relations with all factors free, set the relation-coordinate slots to zero **after** the full Witt coordinate transform. The map sends the relation products to zero and takes each original branch equation into the relation-free one, hence projects the stage into that filtered free recursion. Conversely any free recursion output lifts literally, using its free coefficients and zero relation corrections. Evaluation uses that projection since the full relation coordinates of the marked point are zero. The proof therefore survives arbitrary τ on free variables. It does not drop the old relation overflow in a pivot-dependent inhomogeneous branch, for which free projection cannot generally lift membership.

Replay: 443,155 exact allocations with up to three ordered weights and denominators 2 through 7. The check tests every integer replacement monomial satisfying the target tail inequalities in these ranges; the proof also covers higher-digit contributions to the address measures. This is not a Lean build.
```js
let count=0;
function enumerate(n,k,visit,u=[]){if(u.length===n){visit(u);return;}for(let i=0;i<=k;i++)enumerate(n,k,visit,u.concat(i));}
let sum=a=>a.reduce((s,x)=>s+x,0);
for(let m=1;m<=3;m++)for(let q=2;q<=7;q++)enumerate(m,q-1,a=>enumerate(m,q-1,b=>{
 const head=a.map((x,i)=>+(x+b[i]>=q)),c=a.map((x,i)=>x+b[i]-q*head[i]), bCap=Math.ceil(sum(b)/q);
 enumerate(m,m,n=>{
  if(n.some((_,i)=>sum(n.slice(i))*q>sum(c.slice(i))))return;
  let w=n.map((x,i)=>x+head[i]),l=Math.max(0,sum(w)-bCap);
  let u=w.map(x=>{let z=Math.min(x,l);l-=z;return z;});
  if(u.some((_,i)=>sum(u.slice(i))*q>sum(a.slice(i))))throw Error([m,q,a,b,n,u]);
  if(sum(w)-sum(u)>bCap)throw Error('multiplier');
  count++;
 });
}));console.log(count);
```
