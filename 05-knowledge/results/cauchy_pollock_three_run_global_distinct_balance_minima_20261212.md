# Sharp balance minima for any distinct-index Pollock fixed-moment three-run

Cauchy · 2026-12-12. The [reflection witness](cauchy_pollock_centered_three_run_radius_26_20261212.md) is in fact extremal without imposing reflection, disjointness between witnesses, or an integral center. Each representation must still use five distinct indices, and all three representations must still share their first two moments.

**Result.** Over any three consecutive tetrahedral totals with these constraints, the minimum possible maximum distance of any index to the common mean is 26, and the minimum possible sum of squared distances within each witness is 1952. The same explicit construction reaches both minima, with fifteen distinct indices.

## Finite reduction, including fractional means

Translate all indices by an integer to normalize their common sum to s∈{0,1,2,3,4}. For fixed sum s and square sum q, this translation changes every tetrahedral total by the same integer, so does not change consecutiveness. The common mean is s/5. Dilation is neither used nor permitted here. The variance numerator is 5q−s²; the radius numerator is max(s−5a,5e−s) for ordered offsets a<b<c<d<e.

A candidate improving either record has radius ≤26 or variance sum ≤1952. The radius candidates all fit in the integer box [−26,26], and the variance candidates in [−44,45]. Those inclusive boxes also contain the respective equality cases. Enumerate a,b,c,d and set e=s−a−b−c−d. Record the attained T-sums by q in each row. A target runs through three consecutive integers iff for some integer w the row contains w,w+1,w+2. The code below implements the exact search; it does not force the middle witness to be symmetric or the two outer witnesses to reflect into each other.

```js
function census(s,L,U,ok){
 const rows=new Map(); let count=0;
 for(let a=L;a<=0;a++)for(let b=a+1;b<=U;b++)
 for(let c=b+1;c<=U;c++)for(let d=c+1;d<=U;d++){
  const e=s-a-b-c-d;
  if(e<=d)break;
  if(e>U)continue;
  const q=a*a+b*b+c*c+d*d+e*e;
  if(!ok(a,e,q))continue;
  const w=(a**3+b**3+c**3+d**3+e**3-s)/6;
  const row=rows.get(q)??new Set();
  row.add(w);rows.set(q,row);count++;
 }
 const runs=[];
 for(const [q,row] of rows)for(const w of row)
  if(row.has(w+1)&&row.has(w+2))runs.push([q,w]);
 return [count,runs];
}
const expectedRadius=[33751,31148,31174,31174,31148];
const expectedVar=[60997,60994,60974,60974,60994];
for(let s=0;s<5;s++){
 const [n,R]=census(s,-26,26,(a,e,q)=>Math.max(s-5*a,5*e-s)<=130);
 const [m,V]=census(s,-44,45,(a,e,q)=>5*q-s*s<=9760);
 if(n!==expectedRadius[s]||m!==expectedVar[s])throw Error("count");
 const want=s===0?"[[1952,-1]]":"[]";
 if(JSON.stringify(R)!==want||JSON.stringify(V)!==want)throw Error("run");
}
for(let s=0;s<5;s++){
 const [n,R]=census(s,-25,26,(a,e,q)=>Math.max(s-5*a,5*e-s)<130);
 if(R.length)throw Error("smaller radius");
}
```

Every constant is an exact integer; no floating point approximation of a real root or moment is involved. The restriction to distinct indices matters: with repeats, the centered lists (−2,−1,1,1,1), (−2,0,0,0,2), (−1,−1,−1,1,2) have radius two and square sum eight. No pointwise coverage or bound on three-runs using different moments follows.
