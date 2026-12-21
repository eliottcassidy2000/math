# One- or two-step completion of binary matrix-register towers

The matrix-factor calculation in the [first complete ternary rung](https://github.com/eliottcassidy2000/math/blob/cee0f5180014ca575e3cc53507d0659758234a72/research/lagrange-ternary-wreath-first-complete-ninth-rung.md) extends uniformly. Let V_d=F₂^d and G_d=GL_d(F₂). For d,m≥3 define
```
E(d,m) = (V_d ⊗ V_m) ⋊ G_d,
```
where only the first leg acts. Counting E(d,m) as rung zero, the first complete rung is **one unless d=m≥4, when it is two**. The shape criterion is genuinely exceptional at the square 3×3: an affine cocycle adds one dimension to the first leg there, so the swap never appears. This is a theorem about the binary matrix factors, not about general finite-group towers.

## The first step

The elementary abelian kernel is the 2-core because G_d is nonabelian simple. By the standard description of automorphisms of the linear groups over F₂ (see the [ATLAS](https://brauer.maths.qmul.ac.uk/Atlas/)), modulo inners the only possible extra quotient action is inverse transpose, which cannot lift because the natural module is not isomorphic to its dual for d≥3. This inequivalence is elementary: a form invariant under all elementary transvections has every entry zero, using a moved index different from the two indices of the tested coefficient. The full first step is
```
Aut E(d,m) = (Z_d ⊗ V_m) ⋊ (G_d × G_m),
Z_d = Z¹(G_d,V_d),
```
with the first factor acting on cocycles by conjugation and the second on V_m. This is the usual semidirect-product computation: after quotient adjustment, the remaining choices are the equivariant basis changes on the m identical copies and the complement cocycles. E(d,m) itself is centerless and not complete; every nontrivial change of input (multiplicity) basis is outer.

For d≥4, Z_d=V_d (all cocycles principal). Here is a direct proof without any group-size enumeration. Write x_ij=I+E_ij. If f is a cocycle, the relation x_ij²=1 gives f(x_ij)_j=0. For l not equal to i or j choose k outside {i,j,l}; the commuting transvections x_ij,x_kl give
```
f(x_ij)_l e_k = f(x_kl)_j e_i.
```
Therefore f(x_ij)=a_ij e_i. For three distinct indices the relation x_ij x_jk x_ij x_jk=x_ik gives a_ik=a_jk, by substitution in the cocycle identity. Each a_ij consequently depends only on the column j, and choosing those column values as a vector gives the principal cocycle on the generating transvections.

For d=3, the exact six-variable replay below shows dim Z₃=4. The action a⋅f(x)=a f(a⁻¹xa) is f(x)+(x−1)f(a), so Z₃^G=0, the principal submodule is V₃, and its quotient is trivial. This extension does not split. Its equivariant endomorphisms are precisely F₂: the scalar actions on principal submodule and quotient must coincide (otherwise the extension splits), and there is no map from the trivial quotient into V₃.

## The terminal steps

In a tensor factor with both special linear legs acting, an automorphism induces a quotient action and an intertwining map on the additive 2-core. Twists by inverse transpose on either leg do not lift: restricting to that leg visibly replaces its nontrivial natural composition factors by dual ones. For unequal quotient ranks there is no leg interchange. In the exceptional d=m=3 case the two quotient factors are isomorphic, but their coinvariant spaces differ: the first has dimension m (from Z₃/V₃), the second has zero. Thus no interchange there either. For equal ranks at least four, both legs are natural, and transposition really does interchange them.

All equivariant module endomorphisms are scalars, by commuting with one leg and then the other. The cocycles of the two-leg product are all principal. Restrict to the second leg: the cohomology class is invariant under the first, but it belongs to Z_d⊗H¹(G_m,V_m), with no first-leg invariants. Subtract a principal cocycle to make the restriction zero; values on the first leg then lie in the second-leg fixed space, also zero. Hence without a lifted swap this first-step group is already complete.

In the square d=m≥4 case, the swap gives exactly one additional step with quotient Q=(G_d×G_d)⋊C₂. Its derived subgroup is the product of the two simple legs. Q has no normal 2-subgroup: such a subgroup intersects the derived group trivially, hence centralizes it, and that centralizer is trivial. The normalizer of the derived group in GL(V_d⊗V_d) is exactly Q by the preceding intertwiner calculation. Any automorphism of the new semidirect group preserves the additive 2-core and the characteristic derived subgroup of Q. Its linear part lies in that normalizer, so after an inner adjustment the quotient and module maps are both identity (the representation is faithful). The remaining cocycles vanish modulo principal ones: first kill the restriction to the derived subgroup, then the swap can take values only in its fixed space, zero. Both the quotient and additive invariants have trivial center, proving completeness at step two.

```js
function small(){
const I=0b100010001,act=(m,x)=>[0,1,2].reduce((s,i)=>x>>i&1?s^((m>>(3*i))&7):s,0),mul=(a,b)=>[0,1,2].reduce((s,i)=>s+(act(a,b>>(3*i)&7)<<(3*i)),0);
const gens=[2+(4<<3)+(1<<6),I^8], data=new Map([[I,[0,0,0]]]), queue=[I],mem=[];
let rr=0;const add=x=>{while(x){const j=31-Math.clz32(x);if(mem[j])x^=mem[j];else{mem[j]=x;rr++;break;}}};
for(let i=0;i<queue.length;i++)for(const [j,g] of gens.entries()){const y=mul(g,queue[i]),v=data.get(queue[i]),w=[0,1,2].map(a=>v.reduce((s,x,b)=>act(g,1<<b)>>a&1?s^x:s,1<<(j*3+a)));if(!data.has(y)){data.set(y,w);queue.push(y);}else w.forEach((x,i)=>add(x^data.get(y)[i]));}
return [queue.length,6-rr]
}
if(JSON.stringify(small())!=="[168,4]") throw Error("GL3 cocycle");
```
