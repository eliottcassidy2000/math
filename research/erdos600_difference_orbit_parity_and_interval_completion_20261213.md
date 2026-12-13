# Erdős #600: difference-orbit parity forces a completion page

**PROVED inside the marked three-part difference model.** For every symmetric proper mask S containing zero in an odd abelian group G, the maximum cyclic book of any completion, restricted to the kept cross-arcs, is at least **m−s+H+1**. Here m=|G|, s=|S|, and H=max_{d∉S}(1_S*1_S)(d). This strengthens the global-average lower bound to a bound at a difference attaining the largest marked book. It is sharp for cyclic interval masks and, by exact replay, every symmetric mask in every odd cyclic group through order 33. This does not solve [Erdős #600](https://www.erdosproblems.com/600).

## 1. Charge opposite differences, not the whole board

Use the [marked model](https://github.com/eliottcassidy2000/math/commit/972b92a79c3bf312393a3b26427654f0705773d6): three copies of G, cyclic forward arcs for differences outside S, reverse arcs inside S. The kept arc x_j→(x+d)_(j+1) has m−2s+c(d) three-part pages, where c=1_S*1_S. The unspecified intrapart comparisons are arbitrary.

For d∉S let N(d) count pairs (x,a) with a∈S, summed over the three parts, for which (x+d+a)_j→x_j within part j. Count mixed pages on the 3m kept arcs of difference d:
- A page with its extra vertex in part j is counted exactly by N(d).
- A page in part j+1 is specified by the extra vertex (x+a)_(j+1) with the arc (x+d)_(j+1)→(x+a)_(j+1). Recenter at x+a, reverse the parameter a within S, and sum over j. The count is again N(d).

Thus the orbit total is 2N(d), always even. Also N(d)+N(−d)=3ms, by swapping the endpoints of every intrapart comparison and using S=−S. There are no loops since d∉S. Over the paired orbits d and −d the mixed average is exactly s. If every one of those arcs had at most s mixed pages, all of them would have exactly s, making the individual orbit total 3ms odd. Hence some arc in **every pair of opposite kept difference orbits** has at least s+1 mixed pages. The three-part counts coincide on opposite differences, so choosing c(d)=H proves the bound.

This argument strengthens the [completion-average and subgroup result](https://github.com/eliottcassidy2000/math/commit/309142182b0fc0f4689399749da4dd0e450faaf7): it does not divide by the number of distinct kept differences, and it requires no subgroup or periodicity assumption on S.

## 2. Sharp interval construction and a full-arc formula

For G=Z/mZ let S=[−a,a] with 2a+1=s<m. In each part orient the arc from x to x+t when the representative of t in [1,m−1] is even. The signs σ(t)=+1 for even t and −1 for odd t satisfy σ(−t)=−σ(t).

For any symmetric mask and any common translation-invariant completion, the two same-part contributions to a kept arc of difference d are equal. Together they are
```
s + sum_{t∈S−d} σ(t).
```
In the interval case d∉S means the shifted interval does not cross 0; the alternating sum of its odd number of entries is ±1. Opposite differences have opposite signs and equal c. This attains m−s+H+1, so the optimum over **kept arcs** is exact.

For an interval, this same completion has the following exact maximum over **all** arcs:
```
max( m, floor((m+3 min(s,m−s))/2) ).
```
To see this, first consider backward cross-arcs of difference d∈S, written (x+d)_(j+1)→x_j. Their three-part count is c(d). Each side contributes (m−1)/2 minus the number of positive signs in the nonzero terms of d+S. Its positive and negative sections have lengths a+d and a−d when d is represented in [−a,a]; these lengths have the same parity and the signed sums cancel. Thus mixed pages total m−s, and the largest backward book is exactly m, attained at d=0. The kept maximum is at most m, since c(d)<s for d outside S: equality would mean S+d=S, implying d∈S.

For an internal arc of difference 2h, 1≤h≤(m−1)/2, its internal pages number h: divide the coordinate by two and use the usual cyclic tournament with forward steps 1 through (m−1)/2. The two neighboring shores contribute 2(s−c(2h)), because one pays exactly each one-sided neighborhood difference. For an interval s−c(t)=min(t,m−t,s,m−s) in residues 0≤t<m. Put L=min(s,m−s). The expression h+2min(2h,m−2h,L) has integer maximum floor((m+3L)/2), attained at h=floor((m−L)/2): the upper envelope of the increasing cap h+2L and decreasing cap 2m−3h peaks at (m−L)/2, and the floor point also satisfies 2h≥L.

Finally, **m is a lower bound over all arcs in any completion for every such symmetric mask**. The backward arcs of difference zero have s three-part pages each. Their mixed contribution averages m−s, since within each part the set of steps outside S is symmetric and the two directions of each comparison count once. Thus, for interval masks with 3 min(s,m−s)≤m+1, the all-arc optimum is exactly m. In the middle range the displayed construction is an upper bound, not an optimality claim. This generalizes one side of the [subgroup all-arc calculation](https://github.com/eliottcassidy2000/math/commit/8ab657004ae377c1dc821f76d9a5a01385e40e3d).

## 3. Finite exact check and the remaining conjecture in the model

For a common Cayley completion on an arbitrary symmetric mask, selecting the signs on one representative of each ± pair is sufficient. The parity lower bound is attained iff there is a skew sign vector satisfying
```
|sum_{t∈S−d}σ(t)| ≤ 1 + H − c(d)       for each d∉S.
```
An exact search found such a vector for each of **131,054** marked proper symmetric masks containing zero over the odd cyclic orders 3–33. It enumerates all sign vectors, stopping on a witness; it does not assume orbit types or test a subset of masks. Direct literal triangle counts also verify all three arc types for **153** intervals at odd orders 3–35. The all-order sign problem is open here. The [archived circle antiperiodicity calculation](https://github.com/eliottcassidy2000/math/blob/211c26fe3126bd697991ccce8e493ba123d4ca80/05-knowledge/results/plane_binary_transfer_20261020/circle/circle_antiperiodicity.md) is a useful design parallel: endpoint pairing has to keep the sign on the opposite address, rather than just the orbit size.

## Replay (Node.js)

```js
function census(m){
 const k=(m-1)/2, N=1<<k, pop=(x)=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const shifts=[];
 for(let d=1;d<=k;d++)shifts[d]=Array.from({length:m},(_,a)=>((a-d+m)%m));
 let holes=0, first=null, worst=0, exact=0;
 for(let b=0;b<N-1;b++){
  const S=[0];for(let j=1;j<=k;j++)if(b>>(j-1)&1)S.push(j,m-j);
  const rows=[];let H=0;
  for(let d=1;d<=k;d++)if(!(b>>(d-1)&1)){
   let pos=0,neg=0,c=0;
   for(const a of S){const t=shifts[d][a];if(t<=k)pos|=1<<(t-1);else neg|=1<<(m-t-1);if(!t||b>>(Math.min(t,m-t)-1)&1)c++;}
   rows.push({d,pos,neg,c});H=Math.max(H,c);
  }
  rows.sort((a,b)=>b.c-a.c);
  let minim=Infinity, witness=0;
  for(let x=0;x<N;x++){
   let max=0;
   for(const {pos,neg,c} of rows){const v=2*(pop(pos&x)+pop(neg&(~x)))-S.length;max=Math.max(max,Math.abs(v)+c-H);if(max>=minim) break;}
   if(max<minim){minim=max;witness=x;}if(minim===1)break;
  }
  if(minim===1)exact++;else{holes++;if(!first)first={m,b,S,H,minim,witness,rows};worst=Math.max(worst,minim);}
 }
 return {m,holes,exact,worst,first};
}
function intervalCheck(m,a){
 const n=3*m,k=(m-1)/2,s=2*a+1,S=x=>Math.min(x,m-x)<=a,mod=x=>(x%m+m)%m;
 function arc(u,v){
  const i=Math.floor(u/m),j=Math.floor(v/m),x=u%m,y=v%m;
  if(i===j)return x!==y && mod(y-x)%2===0;
  return (j+3-i)%3===1 ? !S(mod(y-x)) : S(mod(y-x));
 }
 let kept=0,back=0,inside=0,H=0;
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(arc(u,v)){
  const i=Math.floor(u/m),j=Math.floor(v/m),d=mod(v%m-u%m);
  let count=0;
  for(let w=0;w<n;w++)if(arc(v,w)&&arc(w,u))count++;
  if(i===j){inside=Math.max(inside,count);continue;}
  if((j+3-i)%3===1){
   kept=Math.max(kept,count);
   let c=0;for(let t=0;t<m;t++)if(S(t)&&S(mod(d-t)))c++;
   H=Math.max(H,c);
  }else back=Math.max(back,count);
 }
 if(kept!==m-s+H+1 || back!==m || inside!==Math.floor((m+3*Math.min(s,m-s))/2)) throw Error(JSON.stringify({m,a,kept,back,inside,H}));
}
let masks=0,intervals=0;
for(let m=3;m<=33;m+=2){
 const r=census(m);if(r.holes)throw Error(JSON.stringify(r));masks+=r.exact;
}
for(let m=3;m<=35;m+=2)for(let a=0;a<(m-1)/2;a++){
 intervalCheck(m,a);intervals++;
}
if(masks!==131054||intervals!==153)throw Error("bad universe");
console.log({masks,intervals});
```
