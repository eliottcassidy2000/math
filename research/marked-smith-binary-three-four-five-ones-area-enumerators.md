# Three, four and five ones: a gap-composition area dictionary

[Gauss's semigroup dictionary](https://github.com/eliottcassidy2000/math/blob/986f7b13e012969e1307e7ecee35de4c465d9e84/research/marked-smith-binary-discriminant-gap-numerical-semigroups.md) and [Euler's all-deficit support](https://github.com/eliottcassidy2000/math/blob/07bb7d80f07c723d00667ae20d7137448d74bb13/research/marked-smith-binary-all-deficits-at-exact-period.md) do not count words at each deficit. For three through five ones there is an independent gap-composition test valid at every density, with exact generating functions for three and four ones.

Let d=(d_1,…,d_k) be the positive distances to successive ones starting at the marked cut and let n=Σd_i. The last bit must be one: a minimum window of length n−1 omits one of the ones. Thus the mark sits immediately after a one in the cyclic word. The marked prefix is a lightest window at all lengths precisely when, for each r, its **first r distances have maximal sum among r consecutive circular distances**. Indeed, compare the first time at which each r-th one appears. Starting inside a distance can only shorten that wait from the same preceding one. The area is Σ_(i=1)^k (i−1)d_i because an occurrence at position j contributes n−j.

- For k=3 this requires d_1 maximal and d_3 minimal, or d_1≥d_2≥d_3. The area polynomial across all n is
```
sum x^n y^area = x^3 y^3 / ((1−x^3y^3)(1−x^2y)(1−x)).
```
Write d_3=e≥1, d_2=e+v, d_1=e+v+w.
- For k=4 the exact conditions are d_1 maximal and d_4 minimal. The two-window condition follows by comparing d_1+d_2 with d_2+d_3, d_3+d_4 and d_4+d_1. The exact count by size and area is
```
x^4 y^6 / ((1−x^4y^6)(1−x^3y^3)(1−x))
  · [1/(1−x^2y^2) + x^2y/(1−x^2y)].
```
Write d_4=e≥1. If d_2≤d_3, write d_2=e+u,d_3=e+u+v,d_1=d_3+c; the free variables have (size,area) weights (3,3),(2,2),(1,0). If d_2>d_3, write d_3=e+u,d_2=e+u+v+1,d_1=d_2+c; the extra strict unit has weight (2,1), and v contributes multiples of the same weight. No quotient by rotation has been taken.
- For k=5 the same endpoint inequalities hold, plus exactly two additional constraints: d_1+d_2≥d_3+d_4 and d_4+d_5≤d_2+d_3. These are the nontrivial two-window comparisons for the strongest prefix and weakest suffix; the 3-window test is the complement of the latter. This gives the area enumerator by a finite positive-composition sum for each n.

These are **counts** by area, not just support. To convert to a deficit use the mechanical area ((k−1)(n−1)+gcd(k,n)−1)/2 minus the displayed area. Reversing and complementing bits preserves the lightest-prefix condition and the deficit, so the same formulas apply when there are only three, four or five **zeros**: the new prefixes are j−k+S_(n−j), whose area differs by a constant independent of the word.

The direct replay checks the necessary last one, every original prefix inequality and the area in 14,871 words through length 15:
```js
console.log((()=>{

let counts=0;
for(let n=2;n<=15;n++)for(let mask=1;mask<(1<<n)-1;mask++){
 const pos=[];for(let i=1;i<=n;i++)if(mask>>(i-1)&1)pos.push(i);
 const k=pos.length;if(k>5)continue;
 const S=[0];for(let i=1;i<=2*n;i++)S.push(S.at(-1)+(mask>>((i-1)%n)&1));
 let good=true;for(let i=1;i<n;i++)for(let j=1;j<n;j++)if(S[i+j]<S[i]+S[j])good=false;
 const d=pos.map((x,i)=>x-(pos[i-1]??0));
 let test=pos.at(-1)===n;
 if(k>=2)test &&= d[0]===Math.max(...d)&&d.at(-1)===Math.min(...d);
 if(k===5)test &&=d[0]+d[1]>=d[2]+d[3]&&d[3]+d[4]<=d[1]+d[2];
 if(test!==good)throw Error(JSON.stringify({n,pos,good,test}));
 if(good&&d.reduce((s,x,i)=>s+i*x,0)!==S.slice(1,n).reduce((a,b)=>a+b,0))throw Error("area");
 counts++;
}
return counts;

})());
```

For an auxiliary consequence in the coprime semigroup chart, the genus-stability range min(k,n−k)≥2h is also necessary, not just sufficient: for m=min(k,n−k)≤2h−1 take the closed set {0}∪[floor(m/2)+1,m−1]∪[m+1,∞), then repeatedly remove its least positive element until genus h. This leaves m a gap, hence cannot correspond to a binary word. This is a density criterion for the entire genus layer, not a primality or Lean claim.
