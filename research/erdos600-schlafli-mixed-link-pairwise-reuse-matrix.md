# A mixed-link reuse matrix for the Schläfli page screen

The [matching-only overlap cap](https://github.com/eliottcassidy2000/math/blob/4c648c58676dce95a26631678010df77433d1616/research/erdos600-order62-size30-only-three-balanced-pages.md) bounds repeats between identical induced matchings. One can instead put an integer lower bound on each pair of arbitrary link types, then charge all pairwise reuse simultaneously. It is a necessary constraint independent of the reference histogram, not a closure of any outstanding page.

Fix H holes in the smaller board. Let ordinary link types be T=(u,v,e) and W=(U,V,E), and let their induced rectangles overlap on i rows and j columns. For T put k=u−i, l=v−j. Removing those rows and columns loses at most k+l+min(k,e−u)+min(l,e−v) actual edges, as all used degrees are one or two. Define the lower bound
```
 L(T;i,j)=e−k−l−min(k,e−u)−min(l,e−v)
```
and analogously for W. Put g=max(0,(uv−e)+(UV−E)−H), the mandatory shared holes. If z is the number of shared actual edges, then
```
 max(0,L(T;i,j),L(W;i,j)) ≤ z ≤ min(e,E,ij−g).
```
Minimize the left endpoint over all i,j for which the interval is nonempty. Write Z(T,W) for the result, or infinity for an impossible pair. Allowing any i,j up to the two smaller shore sizes is enough for a safe lower bound; using actual ambient shore sizes can strengthen it.

If n_T heads have type T, an actual board edge is used in at most two links. It can therefore pay for at most one pair. The local and global constraints are
```
 (n_T−1) Z(T,T) + Σ_(W≠T) n_W Z(T,W) ≤ e_T  whenever n_T>0;
 Σ_T choose(n_T,2) Z(T,T) + Σ_(T<W) n_T n_W Z(T,W) ≤ x,
```
where x is the actual board edge count. Use the same local constraint for a named reference link if one is already chosen. Each constraint follows by charging literal shared edges, not just rectangle sizes. They apply to the full page, so a reference must be counted or subtracted explicitly.

A mixed example at H=100: take T=(9,9,11) and W=(8,9,11). The exact interval scan gives Z(T,T)=2, Z(T,W)=1, Z(W,W)=0. Therefore if even one T is present, 2(n_T−1)+n_W≤11. The separate type caps would allow six T links and give no bound on W at all. The mixed constraint instead permits at most one W when n_T=6; with n_T=1 it already limits W to eleven. This can be used directly after the linear screens, or to generate a linear cut by conditioning on the count of one high-overlap type.

```js
function Z(t,w,H){
 const [u,v,e]=t,[U,V,E]=w,g=Math.max(0,u*v-e+U*V-E-H);
 let ans=Infinity;
 for(let i=0;i<=Math.min(u,U);i++)for(let j=0;j<=Math.min(v,V);j++){
  function f(u,v,e){
   const k=u-i,l=v-j;
   return e-k-l-Math.min(k,e-u)-Math.min(l,e-v);
  }
  const z=Math.max(0,f(u,v,e),f(U,V,E));
  if(z<=Math.min(e,E,i*j-g))ans=Math.min(ans,z);
 }
 return ans;
}
const t=[9,9,11],w=[8,9,11];
if(String([Z(t,t,100),Z(t,w,100),Z(w,w,100)])!=="2,1,0")throw Error("matrix");
```
