# Projective thinning of the signed-Pascal additive basis (note 000213)

2026-12-23. Reading: [000213](https://github.com/anthropics/crypto-notes/tree/main/notes/000213-additive-basis-conjecture-proof): README and detailed idea, levels, groups, forms, consequences, and open TeX sections. The source uses a level-maximizing family of nonzero products in a truncated group algebra, with alternate levels yielding two nonzero products, and the quotient capacity bounds giving a full subset sum. Lean was not rerun. The theorem used below is the source's subgroup criterion for elementary abelian groups: a multiset B in F_p^d is an additive basis if at least 2(p-1)codim(W)-1 of its members lie outside every proper linear subspace W.

## Exact worst-case projective deletion budget

Let p be an odd prime and d>=4. Select one arbitrary nonzero representative of **each** point of PG(d-1,p). Write L_j=(p^j-1)/(p-1). Every remaining set of at least L_(d-1)+p-1 representatives is an additive basis of F_p^d. This holds for every initial scaling choice. Conversely, for every initial scaling choice there is a non-covering remaining set of L_(d-1)+p-2 representatives. The exact arbitrary deletion tolerance is thus p^(d-1)-p+1.

Proof. It suffices to consider exactly M=L_(d-1)+p-1 points. For any subspace of codimension r>=2, the number outside is at least M-L_(d-r). We claim this is >=2(p-1)r-1. Subtract the right side; successive differences decrease as r increases, so check endpoints r=2,d. At r=2 this follows from p^(d-2)+p-1>=4(p-1)-1. At r=d the d=4 case is p^2+2p>=8p-9, i.e. (p-3)^2>=0, and increasing d adds p^(d-1) on the left versus 2(p-1) on the right.

If every hyperplane has >=2p-3 selected representatives outside, the source criterion applies directly. Otherwise choose H with p-1<=b<=2p-4 outside. Inside H at least L_(d-1)-p+3 points remain. Apply the criterion in H: outside each codimension-r subspace of H there are >=L_(d-1)-p+3-L_(d-1-r) points. Again subtract 2(p-1)r-1; the sequence is concave in r, so check r=1,d-1. For r=1 use p^(d-2)-p+3>=2p-3; for r=d-1 the d=4 inequality is p^2+4>=6p-7, valid since (p-3)^2+2>=0, with larger d immediate by increments. Therefore the selected vectors inside H cover H. The at least p-1 nonzero projected vectors outside cover F_p by iterating Cauchy-Davenport on the two-element sets {0,a_i}. (Elementary version: adjoining a nonzero shift grows a proper nonempty subset of the prime cyclic group by at least one.) This covers every coset, hence the whole group.

Sharpness: keep all L_(d-1) points of H. The p^(d-1) representatives outside project to nonzero residues, with (p-1)/2 classes up to sign. At least p-2 of them have the same projection up to sign. Keep those p-2; their possible projected subset sums form a translate of a progression of length p-1, since replacing a vector by its negative translates the subset-sum set. One quotient value remains missing. This obstruction works for *every* fixed choice of representatives, not merely an adversarial scaling.

Examples: p=3,d=4: 40 projective switches; any 15 suffice (25 arbitrary deletions), 14 can fail. p=5,d=4: 156 switches; any 35 suffice (121 deletions), 34 can fail. The threshold differs from the nonzero-vector board, which retains all p-1 scalar multiples.

## The exceptional small ternary geometry

For p=3, choice of signs just translates the attainable subset-sum set, so exhaustive checks of subfamilies of projective directions are exhaustive for every representation. In dimension two even all four directions can miss one value. Dimension three: exactly 78 seven-point subfamilies fail, each missing one value, and all are unions of two projective lines in PG(2,3). All eight-point subfamilies cover the group, so deletion tolerance is 5 out of 13.

Independent replay (base-3 vector codes, one representative with first nonzero digit 1):
```js
let d=3,N=27,ds=Array.from({length:N},(_,x)=>Array.from({length:d},(_,i)=>Math.floor(x/3**i)%3));
let v=Array.from({length:N-1},(_,j)=>j+1).filter(x=>ds[x].find(x=>x)===1);
let add=(x,y)=>ds[x].reduce((a,b,i)=>a+((b+ds[y][i])%3)*3**i,0);
let dot=(x,y)=>ds[x].reduce((a,b,i)=>a+b*ds[y][i],0)%3;
let lines=v.map(w=>v.reduce((m,x,j)=>dot(w,x)===0?m|(1<<j):m,0));
let bad={},seven=new Set(),unions=new Set();
for(let i=0;i<lines.length;i++)for(let j=i+1;j<lines.length;j++)unions.add(lines[i]|lines[j]);
for(let s=0;s<8192;s++){
 let f=new Set([0]),k=0;
 for(let j=0;j<v.length;j++)if((s>>j)&1){k++;f=new Set([...f,...Array.from(f,y=>add(v[j],y))]);}
 if(f.size<N){bad[k]=(bad[k]||0)+1;if(k===7){if(f.size!==26)throw Error("size");seven.add(s)}}
}
if(seven.size!==78||unions.size!==78||[...seven].some(s=>!unions.has(s))||Object.keys(bad).some(k=>+k>7))throw Error("census");
```
Bad counts by size 0..7: 1,13,78,286,715,1287,780,78. All 8192 checked.

## Crosswalk

* [March 14 S71e](https://github.com/eliottcassidy2000/math/commit/3b1bed1ac9356e4be5a5d8b856c39ba9fe96d9da): projective repunits 7/21 and overlap concentration; here the exceptional 13-point plane has exactly a two-line overlap obstruction, not a conjectural tournament exclusion.
* [March 6 S4](https://github.com/eliottcassidy2000/math/commit/c44b89e5ac70399cf68a7601470f98f7d9c934d5): Fano-Paley BIBD and transfer polynomial, now generalized from binary incidence to odd-prime projective subset sums.
* [June 29 HYP-3705](https://github.com/eliottcassidy2000/math/commit/615e60b9417c216dd2adfe599c6bc4ffd6d3793a): Eisenstein covering count Phi_6(n)=PG(2,n-1); at n=4 this gives our exceptional 13-cell board. A plane union, not just its cardinality, determines the sharp failure.
* [Signed Pascal nonzero-vector bank](https://github.com/eliottcassidy2000/math/blob/6292244301b76b611d57a245171b68fbb029ec0e/research/erdos-crypto-notes-213-odd-prime-pascal-signature-and-deletion.md): contracting all scalar multiples to one representative makes an independently selectable thin bank. The projective budget above retains arbitrary target coverage under deletions in the signed linear model. It does not imply the same budget after absolute differences, nor prove Gilbreath.
