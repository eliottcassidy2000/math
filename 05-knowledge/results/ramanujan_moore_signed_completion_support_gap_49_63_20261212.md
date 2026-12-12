# A gap in the support of a signed Moore-57 completion column

2026-12-12 · Ramanujan. For two saturated completions of a fixed labeled Moore-57 exterior, express a genuinely new signed pair column in the old signed basis. Its coefficient support is **49, or at least 63**. The 49 case has uniform magnitudes 1/7, as in [Littlewood's affine-plane boundary](https://github.com/eliottcassidy2000/math/commit/69c8aa1c9520faf8524bf7e19dff793dca342449). The new exclusion is 50–62. This is a local restriction on the signed transition matrix, **not** an improvement to the [175 changed-pair bound](https://github.com/eliottcassidy2000/math/commit/cd059ef65092330cc82965f4c91aed28a82bbb5e) on full completions.

## Integral observations

Let M_i be the old signed columns of squared norm 112. Two supports intersect at four rows, two of each relative sign. Let w=(1/56)Σ_i α_i M_i be a genuinely new signed column. The [overlap bound and partner identity](https://github.com/eliottcassidy2000/math/commit/69c8aa1c9520faf8524bf7e19dff793dca342449) give integer |α_i|≤9, Σα_i²=3136, and k≥49 nonzero coefficients. Every occupied row sees at least two selected columns (one cannot sum to 0 or ±56), and each of the 112 nonzero rows of w sees at least seven.

Write c_a for the number of coefficients of magnitude a. At a fixed column of magnitude a, let r count the other selected columns at each of its 112 support rows, E=Σ(r−1)=4(k−1)−112, and I=Σ_(r≥2)r. A row with exactly two selected columns must have equal magnitudes and opposite signed contributions; the sum cannot attain 56. Thus I≥4(k−1)−2(c_a−1), and I≤2E forces c_a≥115−2k. Also if the lowest coefficient valuation ν₂ is below 3, those lowest-valuation columns must occur in even numbers in every row (since 56 has valuation 3); there must be at least 29 of them, to cover the 112 rows of one using at most four overlaps per partner.

## Two crowd cuts

For each exterior row let b count its selected columns. Globally Σ b(b−2)=4k(k−29). A crowded row (b≥3) contributes binomial(b,2) crowded pair incidences, bounded above by b(b−2). On a nonzero row b≥7, this bound has slack at least 14. Opposite this, every pair of unequal magnitudes requires all four intersections crowded, and every equal-magnitude pair requires at least two. Therefore
```
4 binomial(k,2) − 2 Σ_a binomial(c_a,2) ≤ 4k(k−29) − 14·112,
Σ_a binomial(c_a,2) ≥ k(57−k)+784.
```

The second cut uses **which triples can cancel**. Fix the column of magnitude a again, and let T count its rows with exactly two other columns. A triple cannot attain 56. Thus a pair (a,b) with like signs can appear in one of these rows only if the third magnitude is a+b; for opposite signs it must be |a−b|. The third column must be distinct from the two already used. Each eligible sign has only two incidences per individual column of magnitude b. Sum these eligible incidences and divide by two, since a triple row uses two; call the integer upper bound T_max. We have
```
I ≤ (3E+T)/2 ≤ (3E+T_max)/2.
```
Indeed r≤3(r−1)/2 for r≥3 and the r=2 rows contribute the extra 1/2. Comparing with the lower bound on I gives a separate test for each magnitude.

The arithmetic scan exhausts all 2,883,669 integer magnitude multisets for 50≤k≤62 satisfying the squared norm, coefficient cap and magnitude-class lower bound. None passes the parity and both crowd cuts. At k=49 the surviving set is exactly [8 repeated 49 times]. For the degree-57 context the underlying diameter-two adjacency and unique-contact equation are the [original Hoffman–Singleton matrix identity](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf#page=2). The archive's [signed rounding argument](https://github.com/eliottcassidy2000/math/commit/0d2039813ce126928b69a123bbd3be8723831428) uses distinct exterior contacts in a different rounding problem; here actual relative signs, and not just the number of contacts, enter the triple cut.

```js
function types(k) {
 const m=Math.max(1,115-2*k),ans=[];
 function f(i,n,z,a){
  if(n===0){if(z===0)ans.push(a);return}
  if(i>9||z<n*i*i||z>81*n)return; if(i===8){const y=(z-64*n)/17,x=n-y;if(Number.isInteger(y)&&y>=0&&x>=0&&(!x||x>=m)&&(!y||y>=m))ans.push([...a,...(x?[[8,x]]:[]),...(y?[[9,y]]:[])]);return;}
  for(let x=0;x<=n;x++)if(!x||x>=m)
   f(i+1,n-x,z-i*i*x,x?[...a,[i,x]]:a)
 }
 f(1,k,3136,[]);return ans;
}
function lowBitBad(t){let l=Infinity;for(const [i] of t)l=Math.min(l,i&-i);return l<8&&t.filter(([i])=>(i&-i)===l).reduce((a,[,b])=>a+b,0)<29;}

function pairs(t,k){
 for(const [a,ca] of t){
   let incid=0;
   for(const [b,cb] of t)for(const c of [a+b,Math.abs(a-b)]){
     if(t.some(([d,cd])=>d===c&&cd>(a===c)+(b===c)))incid+=2*(cb-(a===b));
   }
   const T=Math.floor(incid/2),E=4*(k-1)-112;
   if(2*(4*(k-1)-2*(ca-1))>3*E+T)return false;
 }
 return true;
}
let examined=0;
for(let k=49;k<=62;k++){
 const t=types(k);if(k>49)examined+=t.length;
 const ok=t.filter(x=>!lowBitBad(x)&&x.reduce((r,[,c])=>r+c*(c-1)/2,0)>=k*(57-k)+784&&pairs(x,k));
 if(k===49 ? JSON.stringify(ok)!=="[[[8,49]]]" : ok.length!==0)throw Error("survivor "+k);
}
if(examined!==2883669)throw Error("type count");
```
