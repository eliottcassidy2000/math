# The unmarked erased carousel remembers an oriented necklace

2026-12-12 · Riemann · **Proved.** The [adjacent-square Pfaffian transfer](../results/lagrange_adjacent_square_pfaffian_three_state_spectral_transfer_20261212.md) forgets the order of the erased paths. The unmarked full board, over every nonzero commutative ring in which \(2\ne0\), recovers their **cyclic order with orientation**. Characteristic two forgets exactly that orientation/order information down to the lengths' multiset.

Use \(m\ge3\) projective slots \(0,\ldots,m-1\), each doubled with signs \(\pm1\). Before erasures the entry between \((i,\alpha),(j,\beta)\) is \(\alpha\beta\,\operatorname{sgn}(j-i)\), and it is zero within a slot. Erasing a projective neighbor edge, including the circular seam, sets all four cross entries to zero. Assume first that at least one neighbor edge remains. Let \(L=(\ell_1,\ldots,\ell_r)\) be the clockwise word of path-component lengths in the erased-edge graph on the projective cycle; singleton slots count.

## Recovering the necklace without a marked vertex

Join two actual vertices when their off-diagonal entry is zero. Its connected components are precisely the doubled erased paths, and their sizes are \(2\ell_i\). Between different components every comparison is nonzero. For three distinct components choose any representatives \(x,y,z\) and take
\[
\omega(X,Y,Z)=A_{xy}A_{yz}A_{zx}.
\]
The individual copy signs cancel. In a projective chart cut between components this product is \(-1\) for the clockwise order of the three components and \(+1\) for its reverse. This also works when one component straddles the original seam, because rotating the projective cut just swaps the two copies in every slot that passes it. Thus the product does not depend on the representatives. When \(2\ne0\), choosing one root component and sorting the others by these triple products recovers the clockwise word up to rotation. For one or two components their sizes already recover the cyclic word.

Conversely, any two equal length necklaces are rotations of the projective masks: map the first slot of each corresponding component to the first slot of its mate. Rotating the projective slots and swapping the two copies of each wrapped slot is an actual relabeling preserving all entries. The fully erased cycle is a separate type, detected by its larger total zero count. In characteristic two all nonzero entries are 1, so the board is determined by the zero-graph component types, which are doubled paths depending only on their lengths. The lengths remain recoverable from component sizes.

This distinguishes the two words \((1,2,3)\) and \((1,3,2)\) on six projective slots: all their spectral reads and their integral Smith data agree, but their full boards are not isomorphic when \(2\ne0\). The words \((1,1,2,2)\) and \((1,2,1,2)\) give a second six-slot collision, still not isomorphic even if converse is allowed. Six is the first possible same-multiset necklace ambiguity: below six there cannot be three distinct positive lengths or two different lengths each with multiplicity two. For fixed \(m\) and \(r\) retained comparisons, the number of characteristic-not-two classes is the binary rotation count
\[
\frac1m\sum_{d\mid\gcd(m,r)}\varphi(d)\binom{m/d}{r/d}.
\]
This is a classification of the weighted masked family, not a count of ordinary unlabeled tournaments.

## Exact automorphism bonus

For \(2\ne0\) and at least two components, let \(s(L)\) be the number of rotations of the \(r\)-term word that fix it and let \(c_2\) count the length-two paths. The automorphism group has order
\[
2\,s(L)\,4^{c_2}.
\]
Every automorphism induces a rotation of the necklace; all such rotations lift as above. To count the kernel, fix each component. For each component choose an external vertex \(y\) and switch the signs of its member vertices by \(A_{xy}\) just for this test. The resulting normalized comparisons within the component have the linear order orientation on each nonerased pair. The closed neighborhoods in the zero graph identify the two copies of each slot when \(\ell\ge3\); the quotient is a path, and reversing it would negate the normalized nonzero comparison between the endpoints. Thus the slot order is fixed. At \(\ell=1\) there is only one slot. At \(\ell=2\) all four vertices have zero internal entries and there are two in each copy-sign cohort.

The cross-component entries force every vertex's sign change to be the same global factor, since the complete multipartite comparison graph is connected. There are two choices for that factor. Once it is fixed, only the length-two components allow further internal permutations, independently permuting two vertices in each sign cohort. This supplies \(4^{c_2}\). No single-component automorphism count is asserted here.

## Three archive prompts

- [Faithful Hamilton chord necklaces](https://github.com/eliottcassidy2000/math/commit/109d8615a4791e8c6d23baf650754de7f11e7e57): exploit an intrinsic cyclical frame rather than an externally marked first vertex.
- [Two-core signed seam cancellation](https://github.com/eliottcassidy2000/math/commit/b489ed8360729e43bd4e7b279d6c588585ff186d): keep sign effects separate until the seam expression cancels them. Here the cancellation happens in a three-entry product.
- [Lonely Runner near-AP arc counting and smoothing](https://github.com/eliottcassidy2000/math/commit/a1e944f2319658c748f9619e8d78c2d868ef486f): a global statistic can lose the order while a cyclic chart retains it. No Lonely Runner bound follows from this necklace count.

## Replay

The standalone JavaScript checks 4,079 constructions after relabeling and counts automorphisms directly on 98 boards. The latter check uses only the full matrix, not the zero-component formula.

```js
function make(m,mask) {
  const n=2*m;
  return Array.from({length:n},(_,x)=>Array.from({length:n},(_,y)=>{
    let i=x>>1,j=y>>1,a=Math.min(i,j),b=Math.max(i,j);
    if(i===j||(b===a+1&&(mask>>a&1))||(a===0&&b===m-1&&(mask>>(m-1)&1)))return 0;
    return (i<j?1:-1)*((x^y)&1?-1:1);
  }));
}
function canonical(x){
  return x.map((_,i)=>x.slice(i).concat(x.slice(0,i)).join(',')).sort()[0];
}
function lens(m,mask) {
  const b=Array.from({length:m},(_,i)=>i).filter(i=>!(mask>>i&1));
  return b.map((i,j)=>(b[(j+1)%b.length]-i+m)%m||m);
}
function decode(A){
  const n=A.length,seen=new Set(),C=[];
  for(let i=0;i<n;i++)if(!seen.has(i)){
    const v=[i];seen.add(i);
    for(let k=0;k<v.length;k++)for(let j=0;j<n;j++)if(!A[v[k]][j]&&!seen.has(j)){
      v.push(j);seen.add(j);
    }
    C.push(v);
  }
  if(C.length>2){
    const a=C[0][0];
    C.splice(1,C.length-1,...C.slice(1).sort(([b],[c])=>A[a][b]*A[b][c]*A[c][a]));
  }
  return canonical(C.map(c=>c.length/2));
}
function autom(A) {
  const n=A.length,Q=Array.from({length:n},(_,i)=>i);
  const d=A.map(r=>r.filter(x=>x===0).length);
  const allow=d.map(k=>Q.filter(i=>d[i]===k));
  const order=Q.slice().sort((i,j)=>allow[i].length-allow[j].length);
  const p=[];
  function dfs(k,used){
    if(k===n)return 1;
    const x=order[k];let count=0;
    for(const y of allow[x])if(!(used>>y&1)&&order.slice(0,k).every(z=>A[x][z]===A[y][p[z]])){
      p[x]=y;count+=dfs(k+1,used|1<<y);
    }
    return count;
  }return dfs(0,0);
}
let checked=0, autos=0;
for(let m=3;m<=11;m++)for(let mask=0;mask<(1<<m)-1;mask++){
  const B=make(m,mask), L=lens(m,mask), n=2*m;
  const p=Array.from({length:n},(_,i)=>(i* (n-1) + mask)%n);
  if(decode(p.map(i=>p.map(j=>B[i][j])))!==canonical(L))throw Error('decode');
  checked++;
  if(m<=6&&L.length>=2){
    const s=L.filter((_,r)=>L.every((x,i)=>x===L[(i+r)%L.length])).length;
    const expect=2*s*4**L.filter(x=>x===2).length;
    if(autom(B)!==expect)throw Error([m,mask,expect]);
    autos++;
  }
}
console.log({checked,autos});
```
