# The ternary tournament's fifth ordinary rung has order 221,184

Continue [Gauss's fourth rung of order 6,912](https://github.com/eliottcassidy2000/math/commit/c4143ed5f3e254b70a5c9b3797147831f7790906). The next ordinary automorphism group has order **221,184** and center **C₂⁴**. Its quotient action on the complete order-432 group splits; the entire growth is accounted for by a finite 512-element kernel. This is the tower of the unmarked nine-vertex tournament's group, not the tower of an elliptic point-group normalizer.

## Turn the fourth rung into a 16-element register

Use Gauss's notation G₄=N⋊K, K=P⋊S, P the Heisenberg group of order 27 and S=<a,b | a⁸=b²=1, b a b⁻¹=a³>. Write V=⟨e,f⟩ over F₂ with J(e)=e+f and J(f)=f. A cocycle is specified by its two values on a,b, with the same e coefficient in both. Let u be the cocycle pair (e,e), j the coefficient automorphism J, c the pair (f,f), and d the pair (f,0). Then N=D₈×C₂ with involutory generators u,j,c,d, c and d central, and [j,u]=c.

The K action on N factors through the character χ(a)=χ(b)=1, χ(P)=0 in F₂. Its nonidentity automorphism γ sends u to ud and fixes j,c,d. Indeed conjugating a cocycle by k adds the coboundary of its value at k. The off-fixed-line coefficient of that value is χ(k) times the common e coefficient; the coboundary changes the value at a by f and at b by zero. This is what makes the two previously regenerated central bits unequal at the next rung.

P is normal and is the unique Sylow 3-subgroup. Its centralizer in G₄ is N×Z(P): the S action on P/Z(P) is faithful and P acts trivially on N. Thus N is the unique Sylow 2-subgroup of this characteristic centralizer and is characteristic in G₄. By the previous rung K=G₄/N is complete. Conjugation by the copy of K splits the natural map Aut(G₄)→Aut(K). An automorphism inducing the identity on K fixes P pointwise (P is characteristic and maps injectively to the quotient).

## Exhaust the exact lifts

For each α∈Aut(N) write the images of a,b as (x,a),(y,b). They must satisfy
```
α γ = Inn(x) γ α = Inn(y) γ α,
(x,a)^8=(y,b)^2=1,
(y,b)(x,a)=(x,a)^3(y,b).
```
These conditions are also sufficient by the presentation: the relations on P are unchanged, the shifts commute with P, and the quotient and restriction maps are invertible. The first condition is not merely commuting with γ; it allows the actual inner corrections x,y.

Encode (u,j,c,d) as the four bits of an element, in that order. Enumerate the possible images of involutions u,j and central d; the image of c is their commutator. Keep exactly the bijective maps. Of the 64 automorphisms of N, 32 allow no lifts and 32 allow 16 lifts each. The order is therefore 432·512=221,184.

Since K is centerless, a central element of Aut(G₄) lies in this kernel. It centralizes the conjugations by K iff both shifts are in Z(G₄)=⟨c,d⟩, by φ Inn(k) φ⁻¹=Inn(φ(k)). The remaining kernel commutation is then checked by composing the restrictions and their two shift coordinates. Precisely 16 elements pass; every one squares to the identity, so the center is C₂⁴. In particular the fifth rung is not complete. No later stopping time is claimed.

```js
function fifth(){
 // N coordinates bit0=u,bit1=j,bit2=c=[j,u],bit3=d.
 const mul=(x,y)=>x^y^((x>>1&1)&&(y&1)?4:0),ii=x=>mul(x,((x&3)===3)?4:0),ga=x=>x^((x&1)?8:0),comm=(x,y)=>mul(mul(x,y),ii(mul(y,x)));
 const A=[];
 for(let u=0;u<16;u++)for(let j=0;j<16;j++)for(const d of [0,4,8,12]){
  if(mul(u,u)||mul(j,j))continue;
  const c=comm(j,u);const image=Array.from({length:16},(_,x)=>[u,j,c,d].reduce((v,w,k)=>x>>k&1?mul(v,w):v,0));if(new Set(image).size!==16)continue;
  A.push(image);
 }
 // For each restriction alpha, test S generators a,b each with chi=1. Images are (x,a),(y,b).
 const pr=(a,n)=>{let r=0;for(let i=0;i<n;i++)r=mul(r,i&1?ga(a):a);return r};
 let counts={},triples=[];
 for(const f of A){const X=[];for(let x=0;x<16;x++)if(f.every((v,i)=>f[ga(i)]===mul(mul(x,ga(v)),ii(x))))X.push(x);
  let k=0;for(const x of X)for(const y of X)if(pr(x,8)===0&&pr(y,2)===0&&mul(y,ga(x))===mul(pr(x,3),ga(y))){k++;triples.push({f,x,y});}
  counts[k]=(counts[k]??0)+1;
 }
 return {AutN:A.length,counts,ker:triples.length,order:432*triples.length,triples};
}
const {triples:A,AutN,counts,ker,order}=fifth();
const op=(x,y)=>x^y^((x>>1&1)&&(y&1)?4:0);
const comm=(s,t)=>s.f.every((v,i)=>s.f[t.f[i]]===t.f[s.f[i]])&&
    op(s.f[t.x],s.x)===op(t.f[s.x],t.x)&&
    op(s.f[t.y],s.y)===op(t.f[s.y],t.y);
const center=A.filter(s=>!(s.x&3)&&!(s.y&3)&&A.every(t=>comm(s,t)));
if(AutN!==64||counts[0]!==32||counts[16]!==32||ker!==512||order!==221184||
  center.length!==16||!center.every(s=>s.f.every((v,i)=>s.f[v]===i)&&
    op(s.f[s.x],s.x)===0&&op(s.f[s.y],s.y)===0))throw Error("census");
console.log({AutN,counts,ker,order,center:center.length});
```
