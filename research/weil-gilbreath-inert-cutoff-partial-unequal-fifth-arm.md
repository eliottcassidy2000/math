# An inert prime can kill a fifth triangular arm before the turn

The full equal-turn obstruction now has the [inert-prime calculation](https://github.com/eliottcassidy2000/math/blob/f37b004add832a94dcc5422c132bf14cec41680d/research/littlewood-gilbreath-five-equal-traversals-inert-collision.md) and [Euler's mod-5 closure](https://github.com/eliottcassidy2000/math/blob/6aadd901ea83922d3cafb4779658c39dbd20527b/research/euler-gilbreath-fifth-traversal-impossible-mod-five.md). A restriction also holds for **some unequal turns and partial fifth arms**.

Start with H and then traverse 1 up to J, down to 1, up to K, down to 1, followed by m additional increasing values 2,…,m+1. Do not repeat turning values. Assume H bounds all gaps, K≥7 is odd, and q≡3 (mod 4) is any prime dividing 2K−3. **If J≥(q+1)/2, the word is inadmissible as soon as m≥(q−3)/2.** In particular if q≥7, at most (q−5)/2 new values can be appended on the fifth arm. If q=3 there is already an obstruction on the four completed arms. This does not settle early turns J below the threshold, even middle turns, or actual prime adjacency.

## The first completed turn drops out of the collision

Set T_i=i(i+1)/2, D=J²−1, E=K²−1. Anchor offsets at H+D, after the first complete up/down pair. In half-gap units, the second through fifth offset sets in this chart have the following values and discriminants, where z=8(offset−H−D)+1:

| arm | offset relative to H+D | index range | discriminant |
|---|---|---|---|
| 2 | 1−T_i | 0≤i≤J−1 | 10−z |
| 3 | T_i | 1≤i≤K | z |
| 4 | K²−T_i | 0≤i≤K−1 | 8K²+2−z |
| 5 | E+T_i | 1≤i≤m | z−8E |

Modulo q, 2K=3, so 8E=10 and 8K²+2=20. Put a=z−10. The second arm contains the complete square image of −a, including zero, since J−1≥(q−1)/2. The fifth contains a=(2i+1)² for 1≤i≤m. For m=(q−3)/2 this realizes every **nonzero** square except 1: the indices 0,…,(q−1)/2 give a bijection onto square residues, the first is 1, and the last is 0. The second arm already covers a=0. Since −1 is nonsquare, the second and fifth arms cover every class except possibly a=1, i.e. z=11. The fourth then reads 20−11=9, present at i=1. Hence these three arms already cover the entire field. The initial prime point and first and third arms cannot undo an obstruction.

This argument keeps the square-zero phase rather than waiting until the fifth arm's entire quadratic image is filled. It reuses the [opposite-quadratic-image gate](https://github.com/eliottcassidy2000/abstract-structures/blob/4664c0551ee51a099d11c0992721901506a63b79/abstract-concepts/opposite-quadratic-images-vanishing-shift-gate.md) with a finite boundary exception. The [cycle-wheel prefix cut](https://github.com/eliottcassidy2000/math/blob/309671fcf0701799bf61936f8c3f8193b31ad246/research/weil-gilbreath-cycle-wheel-exact-caps-fourteen-to-twenty-nine.md) supplies the permanent stopping rule once a class is covered, while the [single-seam common-phase test](https://github.com/eliottcassidy2000/math/blob/9f662a0153f98cca05fc6842bf12cd702c859989/research/weil-gilbreath-single-seam-exact-mod15-nested-wheel.md) motivates anchoring all arms at a single marked position.

## Exact check on 2,328 finite instances

```js
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true};
const mod=(a,p)=>(a%p+p)%p,t=i=>i*(i+1)/2;let count=0;
for(let K=7;K<=111;K+=2)for(let p=3;p<=2*K-3;p+=4){
 if(!prime(p)||(2*K-3)%p)continue;
 for(let J=(p+1)/2;J<=Math.max(K+3,(p+1)/2+4);J++){
  const D=J*J-1,E=K*K-1,m=(p-3)/2,L=[];
  for(let i=0;i<=J;i++)L.push(t(i));
  for(let i=0;i<J;i++)L.push(J*J-t(i));
  for(let i=1;i<=K;i++)L.push(D+t(i));
  for(let i=0;i<K;i++)L.push(D+K*K-t(i));
  for(let i=1;i<=m;i++)L.push(D+E+t(i));
  if(new Set(L.map(x=>mod(x,p))).size!==p)throw Error([J,K,p]);
  count++;
 }
}
if(count!==2328)throw Error("coverage");
```
