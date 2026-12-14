# The full two-cycle stabilizer and rational members of each descended chart

Fix \(K=\mathbf F_{q^2}\) for even \(q\), \(\tau(x)=x^q+a\) with \(a+a^q=1\), and a bank consisting of two finite \(\tau\)-cycles and optionally \(\infty\). Write \(\epsilon=1\) when that singleton is included. Its finite parts are affine planes \(x+\langle1,u\rangle\) and \(y+\langle1,v\rangle\), where \(u=x+\tau(x)\) and \(v=y+\tau(y)\).

The [two-cycle structural theorem](https://github.com/eliottcassidy2000/math/blob/fc1ac87b56724fac232d3fb576fc71248a8869b3/research/pgl2_binary_two_cycle_obstruction_exact_direction_count_20261214.md) proves that the full stabilizer fixes infinity, proves the unequal-direction stabilizer has order two, and observes order eight at equal directions in a finite replay. We prove the latter in every field and keep the rational members of each repaired chart.

## Same direction: precisely eight translations, four involutive lifts

For equal directions the finite union is one affine three-plane \(x+T\) with \(T=\langle1,u,x+y\rangle\), so \(T\) is its exact translation subgroup. An affine stabilizer slope \(c\) must satisfy \(cT=T\). If \(c\ne1\), then \(T\) is a vector space over \(\mathbf F_2(c)\), whose degree divides three. This forces \(\mathbf F_2(c)=\mathbf F_8\) and \(T=\mathbf F_8\) since \(1\in T\). But \(\mathbf F_8\subset K\) implies \(3\mid\log_2 q\), so \(\mathbf F_8\subset\mathbf F_q\) and every one of its relative traces vanishes. In contrast \(\mathrm{Tr}(u)=1\). Thus the full stabilizer is \(C_2^3\) consisting of translations.

Since the trace residues of \(x,y\) agree modulo \(\{0,1\}\), the trace of \(T\) is exactly \(\{0,1\}\). Writing \(t_b\) for translation by \(b\), the lifts \(t_b\tau\) consist of four involutions (trace-one \(b\)) and four order-four lifts (trace-zero \(b\)). Conjugation by \(t_c\) changes \(b\) by \(\mathrm{Tr}(c)\), so the four classes of lifts are the pairs \(b,b+1\).

There are \((q/2)\binom{q/2}{2}\) normalized equal-direction banks for each infinity bit. For a fixed projective orbit, the proportion of translated lifts is \(4/8\), so it gives \(|G|/2\) bank–translated-lift pairs. The translated return class has size \(|G|/q\), so each orbit has \(q/2\) representatives in the chosen translated chart. Hence exactly \(\binom{q/2}{2}\) descended classes of each size 8 and 9 admit a translated lift. This is a slice, not a count of all descended classes. Over \(\mathbf F_{64}\) there are six such descended classes per size alongside the [twelve obstructed classes](https://github.com/eliottcassidy2000/math/blob/18daab5ff65d86553840147b9dec027e105cb0a4/research/pgl2_even_quadratic_chart_obstructions_exact_all_sizes_via_translation.md).

## Which chart can even carry a rational mark?

On \(x+w\), \(w\in T\), the fixed-point condition for \(t_b\tau\) is \(b=u+\mathrm{Tr}(w)\). Only the paired lifts \(b=u,u+1\) have fixed finite members, four each. All other lifts fix no finite members. In the unequal-direction case the two available lifts have order four and also fix no finite members. Every lift fixes infinity on the ambient line.

Use the [exact chart-count criterion](https://github.com/eliottcassidy2000/math/blob/b3b8853775a092df6d92b3750a7bbfcc06fb3a8f/research/pgl2_frobenius_all_extension_fixed_powers_cross_ratio_20261214.md#stable-classes-versus-descended-charts-exact-counts-in-every-extension): a containing extension of multiplier \(m\) permits exactly the lifts whose norm order divides \(m\). Stabilizer conjugacy classes of these lifts give charts up to rational projectivity. Rational bank members correspond to original points fixed by the associated semilinear lift. Put \(g=|\mathrm{PGL}_2(\mathbf F_q)|\).

| Direction and multiplier | Fixed charts before rational quotient | Rational chart classes | Rational member counts per class |
|---|---:|---:|---|
| Equal, odd \(m\) | \(g/2\) | 2 | \(4+\epsilon,\epsilon\) |
| Equal, even \(m\) | \(g\) | 4 | \(4+\epsilon,\epsilon,\epsilon,\epsilon\) |
| Unequal, odd \(m\) | 0 | 0 | none |
| Unequal, even \(m\) | \(g\) | 2 | \(\epsilon,\epsilon\) |

In particular a descended eight-point bank in this slice has two rational chart classes in the original extension: one with four rational bank members and one with none, so the ability to name a rational mark depends on the chart.

**Archive connections.** [Trace-one Sylow reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/trace-one-sylow-obstruction-census.md) isolates the translation bit. [Ordered-mark saturation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/frobenius-ordered-mark-saturation.md) separates chart stability from available rational marks. [Hidden interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) motivates retaining the paired lifts as named data. These are finite chart comparisons.

The replay checks the translation and lift inventories for every two-cycle bank at \(q=2,4,8,16\). Non-affine exclusion uses the cited structural theorem.

```js
console.log((() => {
function run(q,poly){
 const Q=q*q;
 function mul(x,y){let a=0;while(y){if(y&1)a^=x;y>>=1;x<<=1;if(x&Q)x^=poly;}return a;}
 function pow(x,n){let a=1;for(;n;n>>=1,x=mul(x,x))if(n&1)a=mul(a,x);return a;}
 const f=Array.from({length:Q},(_,x)=>pow(x,q)), a=f.findIndex((v,x)=>(v^x)===1), tau=x=>f[x]^a;
 if(a<0)throw Error("trace");
 let C=[];for(let x=0;x<Q;x++){const c=[x,tau(x),x^1,tau(x)^1];if(Math.min(...c)===x)C.push(c);}
 let equal=0,unequal=0;
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
  const X=C[i].concat(C[j]), B=new Set(X), T=X.map(x=>x^X[0]).filter(b=>X.every(x=>B.has(x^b)));
  const even=(C[i][0]^C[i][1]^C[j][0]^C[j][1])<=1;
  if(T.length!==(even?8:2))throw Error("stabilizer");
  const profiles=T.map(b=>[((b^f[b])===1)?2:4,X.filter(x=>(tau(x)^b)===x).length].join(":")).sort().join(",");
  if(profiles!==(even?"2:0,2:0,2:4,2:4,4:0,4:0,4:0,4:0":"4:0,4:0"))throw Error("lift profile");
  if(even)equal++;else unequal++;
 }
 return [q,equal,unequal,equal/(q/2),unequal/q];
}
return [[2,7],[4,19],[8,67],[16,283]].map(([q,p])=>run(q,p));
})());
```
