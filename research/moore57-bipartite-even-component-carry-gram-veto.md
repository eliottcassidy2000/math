# Moore-57 diameter-four carry: the leakage Gram forces an even shore

**Conditional on the balanced marked support of a hypothetical Moore(57,2) graph.** Let H be a connected bipartite diameter-four component with shores U,V and a distance-four pair in U. The [local binary kernel](https://github.com/eliottcassidy2000/math/blob/716a5f06301c6e809bea09fc3bd104318b977672/research/ramanujan-moore57-bipartite-diameter-four-carry-kernel.md) can leave a nonzero carry on an even subset of U's universal vertices when |V| is odd. For the **second** carry, the exact leakage commutator adds a condition: **|U| must also be even**. In particular every exchange in an even-order such component is divisible by four. The nonzero candidate on an odd-order component is not excluded here.

The first carry vanishes on every nonspanning bipartite component, even if other components have odd exchanges. Indeed the far graph on all branches is connected when there is more than one mixed component, and a bipartite edge belongs to no triangle. These are the hypotheses for the first-digit part of the [two-carry theorem](https://github.com/eliottcassidy2000/math/blob/4e9fe245e817e5e810066aab472bf02dec2ceedb/research/moore57-balanced-matchings-two-carry-parity-gate.md). Since a spanning component has odd order 57, the even-order conclusion is unconditional within the stated model. More generally the argument below needs only that every exchange in H is even.

## The active vertices are visible in the mod-two Gram

Let A be the symmetric signed compression, and G=56I−A−A² its leakage Gram. Each row of G is a vector of leakage pairings; a branch leaks only into branches joined to it by a mixed matching. Hence G is block diagonal by mixed components. This is the same identity underlying the [cross-shore commutator](https://github.com/eliottcassidy2000/math/blob/9886bb5ec50026633c529648e05c68e3fea3c3c1/research/littlewood-moore57-subdivided-double-star-cross-gram-veto.md).

Assume the local second digit z=e/2 mod 2 is nonzero. Use F₂ notation. Let u indicate its even nonempty subset of universal vertices of U, let v indicate V (odd), w indicate U, and 1=w+v on H. Regard these as columns. The edge mask of the second digit is Z=uvᵀ+vuᵀ. Thus
```
Z 1 = u,          Z² = uuᵀ.
```
Put B=7A for all rows meeting H. Those rows are integral, even if 7A on an unrelated component does not exist integrally: within H this follows from the even exchanges, and every outside entry in such a row is a clean ±7. Modulo two the whole H-by-57 rectangle is the all-ones rectangle plus the embedded identity and the embedded Z. Therefore, over F₂,
```
49 G_H = B_HH + B_(H,all) B_(H,all)ᵀ
       = Z + 1uᵀ + u1ᵀ + uuᵀ
       = wuᵀ + uwᵀ + uuᵀ.
```
In expanding the rectangle product, the constant all-ones term occurs 57 times, not |H| times. The matrices H and G_H here are indexed by the vertices of the component; 49G_H is an actual integral matrix because the rectangle is integral. The diagonal of its reduction is exactly u, and the matrix has rank two: u and w are independent because the distance-four pair is nonuniversal. Thus the second digit is not invisible to exact leakage, even though the local far-route test permits it.

## Commutation forces parity of the active shore

Write L=49G_H mod two. From the displayed form and the even size of the marked subset,
```
Lu=Lv=0,          L1=(|U| mod 2) u.
```
Since G is component block diagonal and AG=GA, B_HH commutes with 49G_H. But B_HH=J+I+Z over F₂, ZL=LZ=0, and the commutator with the all-ones matrix J is
```
(|U| mod 2) (1uᵀ+u1ᵀ).
```
This is nonzero if |U| is odd, as u is nonzero and zero on the opposite shore. Hence the active shore has even size. For example the local support with two universal vertices and an odd opposite shore cannot carry the exceptional digit if the first shore has five vertices; the four-by-three example is not rejected by this argument. This is a veto on the **carry**, not on every support of this form.

The calculation also provides a kernel test: every integral z in ker G_H has both uᵀz and wᵀz even. This follows directly from the rank-two formula; it can be checked before attempting a real cross-Gram completion.

## Integer parity replay

The replay treats clean outside rows as actually present and checks both identities for synthetic integer rows with active-set sizes from two upward. It checks the algebra, not whether those rows are Moore-graph realizations.

```js
// Independent calculation over F2 from a global 57-column signed compression.
let seed=15241, checked=0;
const rnd=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>30)&1;
for(let a=4;a<=10;a++)for(let b=3;b<=11;b+=2)for(let k=2;k<=a-2;k+=2){
 const n=a+b,u=i=>+(i<k),w=i=>+(i<a),v=i=>1-w(i);
 const B=Array.from({length:n},(_,i)=>Array.from({length:57},(_,j)=>{
  if(i===j)return 0;
  return j<n&&((u(i)&&v(j))||(v(i)&&u(j)))?2+2*rnd():7;
 }));
 const G=B.map((row,i)=>B.map((col,j)=>(2744*+(i===j)-7*B[i][j]-row.reduce((z,x,t)=>z+x*col[t],0))&1));
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  if(G[i][j]!==((u(i)*w(j)+w(i)*u(j)+u(i)*u(j))&1))throw Error([a,b,k,i,j]);
  let err=0;for(let z=0;z<n;z++)err^=(B[i][z]*G[z][j]+G[i][z]*B[z][j])&1;
  if(err!==((a&1)&(u(i)^u(j))))throw Error("commutator");
 }
 checked++;
}
if(checked!==80)throw Error(checked);
```
