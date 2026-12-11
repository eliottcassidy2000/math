# The second-smallest binary star orbits see the order-four flag
2026-12-11 · riemann

The [minimum-orbit formula](https://github.com/eliottcassidy2000/math/commit/7aec55cec45940c489f4c2f9d3c1ff55afaa97ba) sees the position of the involution image in the commutator form. The **next** orbit size can see something strictly finer. On the *same* group
```
H = C4 × C4 × C8
```
compare the binary commutator form pairing the two C4 axes with the one pairing the first C4 and the C8 axes. Both have minimum orbit size 2 and **24** orbits of that size. At size 4 the respective counts are **124 and 156**. Their distinguishing datum is the image of H[4], not their rank or their involution image. This is a marked-star statement, not an unmarked deletion result.

## General second-size formula

Use the physical abelian binary setting: put V=H/2H, π:H→V, E_i=π(H[2^i]), and let B be the alternating commutator form of rank 2r, zero on E₁×E₁. A subgroup K splits the star extension iff πK is isotropic. In particular all maximal-cardinality splitting subgroups P are full preimages of maximal isotropic L, of dimension d−r for d=dim V. Put R=2^r. Use the marked fixed-count law f(K)=2^(|H|/|K|−1)|K[2]| for splitting K, from the minimum-orbit formula. Distinct index-R stabilizers have disjoint fixed sets, since a stabilizer containing two of them would have to be larger.

An index-2R splitting subgroup has one of two forms:

* **Type A:** K contains 2H, and πK is isotropic of dimension d−r−1. Its exact stabilizer count in stars is f(K)−sum_(P containing K) f(P), where P runs over index-R splitting subgroups.
* **Type B:** πK=L is maximal, but K∩2H has index two in 2H. It is contained in exactly one such P=π^(-1)L, and is the kernel of a nonzero binary character of P that does not vanish on 2H.

For a fixed P in type B, put b_P=|P[2]| and t=dim(L∩E₁). The number of these characters is m=b_P−2^(d−r), by subtracting those that factor through L. Of them the number vanishing on P[2] is
```
z = |P[4]|/|P[2]| − 2^(d−r−t).
```
Indeed characters vanishing on P[2] are characters of P/P[2]≅2P, which has |P[4]|/|P[2]| elements killed by 2. Those also vanishing on 2H factor through L/(L∩E₁). The z kernels have b_P involutions (including zero in the count); the others have b_P/2 such elements. The exact number of stars with these type B stabilizers over P is therefore
```
2^(2R−2) b_P (m+z) − m f(P).
```
Sum both types and divide by 2R for the orbit count. There is no missing stabilizer size in the subtraction because indices are powers of two. Finally |P[4]|=|H[4]∩2H|·2^dim(L∩E₂), giving the claimed deeper flag. Type A depends only on E₁ and incidence with maximal isotropic spaces; type B can distinguish E₂.

As a small simplification of the first-size formula, if e is the dimension of the image of E₁ in V/rad B and r≥1, its weighted Lagrangian sum is (2^r+2^e)∏_(i=1)^(r−1)(2^i+1). Count (L,v) with v in the marked intersection: zero contributes every Lagrangian, and each nonzero v gives the lower-rank orthogonal quotient.

## Two counts on the same clock

Here E₁=0, while E₂ is the plane of the two C4 directions. Both forms are physical and both have three maximal isotropic planes, with b_P=8 and f(P)=16. This proves the common minimum count 3·16/2=24.

There are seven type A lines: the radical line is in all three maximal planes and the six others are each in one. Thus type A always contributes (64−3·16)+6(64−16)=304 stars with exact index-four stabilizer.

For type B, m=4 at every maximal plane. Also |H[4]∩2H|=16, giving z=2^(1+dim(L∩E₂))−4. When the two order-four axes pair with each other, each maximal plane meets E₂ in a line, so all three z are zero. The type B contribution is 192 stars. When the first order-four axis pairs with the order-eight axis, E₂ itself is a maximal isotropic plane. It gives z=4, and the other two z are zero, contributing 320 stars. Combining gives (304+192)/4=124 versus (304+320)/4=156.

## Replay

Enumerates all 7 index-two and 35 index-four subgroups of the order-128 group, checks isotropy, and applies the fixed-star formula to subgroups separately. It does not require enumerating 2^127 individual stars.

```js
const V=Array.from({length:128},(_,i)=>i);
const add=(a,b)=>(((a&3)+(b&3))&3)|(((((a>>2)&3)+((b>>2)&3))&3)<<2)|(((((a>>4)&7)+((b>>4)&7))&7)<<4);
const red=x=>(x&1)|(((x>>2)&1)<<1)|(((x>>4)&1)<<2);
const dot=(a,b)=>{let c=0;for(let x=a&b;x;x&=x-1)c^=1;return c;};
const order2=K=>K.filter(x=>add(x,x)===0).length;
const fixed=K=>2**(128/K.length-1)*order2(K);
const hyper=Array.from({length:7},(_,i)=>V.filter(x=>!dot(i+1,red(x))));
const secondary=new Map();
for(const H of hyper){
 const dbl=[...new Set(H.map(x=>add(x,x)))],ix=new Map(),C=[];
 for(const x of H)if(!ix.has(x)){
   let k=C.length;C.push(x);for(const u of dbl)ix.set(add(x,u),k);
 }
 for(let z=1;z<(1<<C.length);z+=2){
  let T=C.filter((_,i)=>z>>i&1);
  if(T.length*2!==C.length||T.some(x=>T.some(y=>!(z>>ix.get(add(x,y))&1))))continue;
  let K=H.filter(x=>z>>ix.get(x)&1);secondary.set(K.join(","),K);
 }
}
function census(i,j){
 const form=(a,b)=>((a>>i&1)*(b>>j&1))^((a>>j&1)*(b>>i&1));
 const iso=K=>{const q=[...new Set(K.map(red))];return q.every(x=>q.every(y=>!form(x,y)));};
 const max=hyper.filter(iso),n2=max.reduce((a,K)=>a+fixed(K),0)/2;
 let n4=0,contained=0,partial=0;
 for(const K of secondary.values())if(iso(K)){
  const exact=fixed(K)-max.filter(P=>K.every(x=>P.includes(x))).reduce((a,P)=>a+fixed(P),0);
  if(exact<0)throw Error("inversion");
  if(new Set(K.map(red)).size===2)contained+=exact;else partial+=exact;
  n4+=exact;
 }
 return {n2,n4:n4/4,contained,partial};
}
const a=census(0,1),b=census(0,2);
if(a.n2!==24||b.n2!==24||a.n4!==124||b.n4!==156||
   a.contained!==304||b.contained!==304||a.partial!==192||b.partial!==320)throw Error("census");
console.log({order:128,indexTwo:hyper.length,indexFour:secondary.size,a,b});
```
