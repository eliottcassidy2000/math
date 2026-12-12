# The exact weighted Newton polygon of a moved tournament module

The [individual prime-power deck cutoffs](https://github.com/eliottcassidy2000/math/commit/844b40190a5d0bd4697c9482c6ad2b6d188187a5) for the eight-vertex seeds have a general convex counterpart. Let $A,B$ be distinct strong seed tournaments of size $s$ with the same proper induced decks. Let $1+V$ be the inventory of all induced subtournaments of A, in the free algebra of ordered strong-component words. For $w>0$, put
$$a(w)=\min_{\text{nonzero coefficients }c_C\text{ of }V}
        \{v_p(c_C)+w|C|\}.$$
In a word of A's move one B by $L>0$ slots, and let $D_L$ be the difference of the **full** deck inventories, before or after the two-vertex strong wrapper. If $j=v_p(L)$, then
$$
\min_{\text{nonzero coefficients }b_C\text{ of }D_L}
   \{v_p(b_C)+w|C|\}
=s w+a(w)+\sum_{i=0}^{j-1}\min\{1,(p-1)p^i a(w)\}.
$$
This gives the complete supported lower Newton polygon straight from the seed's own polygon. The prime-to-$p$ part of the displacement never enters. A supported polygon does not necessarily specify every individual coefficient or every cutoff between its vertices.

## Proof

The weighted coefficient minimum is multiplicative on the free algebra. Its associated initial algebra embeds in the free algebra over $\mathbb F_p[\pi]$, with $\pi$ central and keeping the coefficient valuation, and the latter has no zero divisors. This also explains why a tie between different words or valuations is not a reason to discard the leading part.

Factor $L=p^j u$. The factor $(1+V)^{p^j}-1$ changes by multiplication by a geometric sum with constant term $u$, hence of weight zero. For the $p$-power part there is the identity
$$(1+V)^{p^j}-1=V\prod_{i=0}^{j-1}\Phi_{p^{i+1}}(1+V).$$
Each factor has constant coefficient $p$, unit leading coefficient at exponent $(p-1)p^i$, and every intermediate coefficient divisible by $p$, by reduction modulo $p$. The middle terms have strictly higher weight than the smaller of the two endpoint weights. If the endpoints tie, their constant and positive-degree parts cannot cancel. Multiplicativity proves the sum formula for this factorization.

The inventory difference of the two module arrangements is this series commuted with the letter difference $[B]-[A]$, up to identical outside factors of weight zero. In the commutator the terms starting with a full B letter cannot cancel: the other inventory series contains no B letter at all and has no constant term. The leading weight therefore increases by exactly $sw$. Adding a fixed wrapper uses smaller core cards and adds at least one to the grade whenever a wrapper vertex is used, so those new terms have strictly larger weight.

## An exact range for first nonzero decks

Let $\rho$ be the first degree of $V$ with a unit coefficient, and define
$$\tau=\min_{|C|<\rho}v_p(c_C)/(\rho-|C|),$$
using only nonzero coefficients and setting the empty minimum to infinity. For $w<\tau$ the seed has $a(w)=\rho w$. At a desired precision $1\le e\le j+1$, take $t=j-e+1$. If $t=j$, or if
$$\frac{1}{(p-1)p^t\rho}<\tau,$$
there is a weight below $\tau$ at which exactly the first $t$ cyclotomic factors select their leading monomials and the rest select $p$. Choose it strictly between the adjacent factor breakpoints; omit a nonexistent bound at either end. This exposes the vertex $(s+\rho p^t,j-t)$. Modulo $p^e$ the first differing deck thus has exactly $s+\rho p^t$ vertices: smaller degrees cannot have valuation $\le j-t$, and the selected vertex attains equality. This recovers the long geometric part of the eight-vertex staircase without inspecting its higher-degree words.

The [infinitesimal seed logarithm](https://app.slack.com/archives/C0CR5PHT4LR/p1797065748258449) instead describes the high-precision end grade by grade. The [exact slope change at infinity](https://github.com/eliottcassidy2000/math/commit/2ac06d432c0342b3b23e25a694da37b512f0a119) motivated retaining a weight on card size as well as coefficient valuation. The two are different observables: this polygon prices the whole deck, while the crown ratio is a scalar read. The replay checks the factorization's weight formula directly in 204 noncommutative examples.

```js
function replay(){
function data(p,v,wN,wD,M,wts){
 const val=n=>{let v=0;while(n&&n%p===0){n/=p;v++;}return v;};
 const V=new Map(wts.map(([i,d,n])=>[i,[d,n]]));
 const U=new Map([["",[0,1]],...V]);let F=new Map([["",[0,1]]]);
 const cutoff=60;
 for(let j=0;j<p**v;j++){
  const out=new Map;
  for(const [x,[dx,a]] of F)for(const [y,[dy,b]] of U)if(dx+dy<=cutoff){
   const z=x+y,r=((out.get(z)?.[1]||0)+a*b)%M;
   if(r)out.set(z,[dx+dy,r]);else out.delete(z);
  }
  F=out;
 }
 F.delete("");
 const weight=a=>Math.min(...[...a.values()].map(([d,c])=>d*wN+val(c)*wD));
 const W=weight(V);let expected=W;
 for(let i=0;i<v;i++)expected+=Math.min(wD,(p-1)*p**i*W);
 if(weight(F)!==expected)throw Error(JSON.stringify({p,v,wN,wD,expected,r:weight(F)}));
 return 1;
}
let checks=0;
for(const p of [2,3])for(let v=0;v<=2;v++)for(let n=1;n<=17;n++){
 checks+=data(p,v,n,17,p**30,[["X",1,p**2],["Y",3,p],["Z",7,1]]);
 checks+=data(p,v,n,17,p**30,[["X",1,p],["Y",2,1]]);
}
return checks;
}
console.log(replay());
```
