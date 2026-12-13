# Batch the span-three cut requests: 1.636399n expected queries

**Result.** For a uniform physical complement line with a fixed Hamilton spine and known outer-forward representative, there is an exact algorithm for the complete paired cut history with expected query count below 1.680741n+O(1). This improves the [in-place left-to-right policy](https://app.slack.com/archives/C0CR5PHT4LR/p1797124953011579), and improves further to 1.636399n+O(1) with the three-pass fallback below. Neither is asserted optimal. Correctness is deterministic for all inputs; the probability model enters only the cost.

## Local decomposition

Read all span-two bits. At an interior cut the two crossing span-two bits either differ, which settles both histories, or agree, which leaves one unsettled side. Write A=1 for agreement. The finite vector of A values is independent fair bits, since the initial chord bit and all successive agreements determine the full span-two binary word bijectively. For an unsettled cut, its span-three test is to see at least one bit opposite to the span-two common bit, among the three span-three chords that cross it.

A span-three chord crosses three consecutive cuts. Thus the span-three tests separate into components: link unsettled cuts at distance at most two. A component word w starts and ends with 1 and has no 00. Distinct component tests depend on disjoint span-three chord variables. A fully interior component of shape w has probability 2^(-(|w|+4)) at each specified start: it is bracketed on both sides by two zeros. Its two possible assignments of the first requested bit are equivalent by complementing every span-three bit. When consecutive active entries have distance one they request the same bit; when they have distance two the intervening disagreement flips the requested bit.

For each component of word length at most eight, use the minimum-expected-cost decision tree computed by the recurrence below. Keep normal left-to-right scanning on all longer components and on exceptional boundary components (one can simply preserve the ordinary scan whenever the component does not fit the interior criterion). This resolves **all** span-three tests; after it, the history algorithm resumes its unchanged ascending-span scan. The later state depends only on the resolved tests, not which queries certified them.

Example: for w=11, the tests are OR(a,b,c) and OR(b,c,d). From the left, the expected cost is 11/4. Query b then c if needed: a common success settles both, and if both fail then read a,d. That costs exactly 2 queries on average.

## Exact bounded replay

For a state with all queried bits fixed, delete successful tests. A test with every entry queried and none successful is also settled. Otherwise choose an unqueried chord in some unsettled test. The optimal remaining expected number is one plus the minimum of the average costs of the two states obtained by revealing that chord. A fresh bit is fair and independent; querying an unrelated bit cannot improve the optimum. The left-to-right comparator takes the smallest permissible chord instead of the minimum. The recursion works in dyadic rationals, with exact binary representation at these lengths.

For component lengths 1 through 8, the number of words is 1,1,2,3,5,8,13,21. Their total expected saving per spine position is precisely **45091/524288 = 0.0860042572021484375**; the program below computes the sum. Each component is counted once at its first cut. No behavior on other components is charged as a saving. This yields leading cost 1.766744487316…−0.086004257202… = 1.680740230114… .

For completeness the replay independently checks the old coefficient. At span s, the pre-query bank of a cut consists of all shorter chords crossing it and all earlier (leftward start) span-s chords crossing it. A cut is still unsettled precisely when its bank is monochromatic. For a selected set of cuts with U distinct bank chords and c connected components of the bank intersection graph, simultaneous unsettlement has probability 2^(c−U); inclusion–exclusion counts the probability the current chord is needed. In the interior each bank contains at least s(s−1)/2−1 shorter chords, so the tail beyond s=10 is at most ∑ s·2^(2−s(s−1)/2) < 1.3×10^(-15). End effects total O(1): only O(s) chords at span s have nonstationary banks, each cut has at least s−2 shorter crossing chords everywhere, and the query bound O(s·2^(3−s)) is summable even with that O(s) factor. The known outer bit is only used at the last span. The bounded component optimizations alter the boundary term by O(1).

```javascript
const text=console.log;
function costs(word) {
  let windows=[], v=0;
  for(let i=0;i<word.length;i++)
    if(word[i]==='1') windows.push([[i,i+1,i+2],v]); else v^=1;
  const m = word.length+2, pow=Array.from({length:m},(_,j)=>3**j), cache=new Map();
  function f(state, optimal) {
    const key=2*state+Number(optimal);
    if(cache.has(key)) return cache.get(key);
    const a=pow.map(q=>Math.floor(state/q)%3), candidates=new Set();
    for(const [J,b] of windows)
      if(!J.some(j=>a[j]===b+1)) for(const j of J) if(!a[j]) candidates.add(j);
    let result=0;
    if(candidates.size) {
      result=Infinity;
      for(const j of [...candidates].sort((x,y)=>x-y)) {
        result=Math.min(result,1+(f(state+pow[j],optimal)+f(state+2*pow[j],optimal))/2);
        if(!optimal) break;
      }
    }
    cache.set(key,result);
    return result;
  }
  return [f(0,false),f(0,true)];
}
let savings=0, rows=[];
for(let d=1;d<=8;d++) {
 let r={d,count:0, coeff:0};
 for(let x=0;x<2**d;x++) {
   let w=x.toString(2).padStart(d,'0');
   if(w[0]!=='1'||w[d-1]!=='1'||w.includes('00')) continue;
   const [left,best]=costs(w);
   r.count++; r.coeff+=(left-best)/2**(d+4);
 }
 rows.push(r);savings+=r.coeff;
}
text({rows,savings,newConstant:1.766744487316-savings});
function scanRate(s){
 const banks=Array.from({length:s},()=>[]);
 let id=0;
 for(let a=-s+1;a<s;a++)for(let d=2;d<=s;d++){
   if(d===s&&a>=0)continue;
   for(let k=0;k<s;k++)if(a<=k&&k<a+d)banks[k].push(id);
   id++;
 }
 if(s===2)return 1;
 let sum=0;
 for(let m=1;m<(1<<s);m++){
   let seen=new Set(),sets=[], count=0;
   for(let k=0;k<s;k++)if(m>>k&1){
     let S=new Set(banks[k]);count++;
     let after=[];
     for(let t of sets){
       if([...t].some(x=>S.has(x)))for(let x of t)S.add(x);else after.push(t);
     }
     after.push(S);sets=after;
     for(let x of S)seen.add(x);
   }
   sum+=(count%2?1:-1)*2**(sets.length-seen.size);
 }
 return sum;
}
let scanTotal=0, rates=[];for(let s=2;s<=10;s++){rates.push(scanRate(s));scanTotal+=rates.at(-1);}
text({rates,scanTotal,net:scanTotal-45091/524288});
```

**Scope.** This is a query bound on the full marked cut history, not on the triangle increment, and not a uniform-last-class or blue-conditioned query bound. The saving is only from reordering queries within one span; no change is made to what counts as a cut or to the physical line operation.

## Use the fixed three-pass ordering as the fallback

[Gauss's three-pass strategy](https://github.com/eliottcassidy2000/math/commit/b87530b85540163b90d537ecfbeec5e76563a51f) processes span-three chord starts by residue modulo 3, increasing within each residue. This can be combined with the adaptive component rule: apply the optimal tree to components of length at most eight; for all others follow the three-pass order. The fallback and the optimized components use disjoint bits.

The three-pass query rate at span three is 73/128 (conditional start-residue rates 7/8, 17/32, 39/128); the full three-pass coefficient is about 1.680806987316. In this comparator each component word has three equally frequent starting residues. Compare its optimal tree to the phase-average comparator; by exact replay the contribution saved over widths up to eight is 23283/524288 = 0.0444087982177734375 per spine position. Thus the hybrid has **1.636398189099n+O(1)** as an upper bound. This does not rely on the fixed-order optimality assertion. The two programs below run separately from the earlier block.

```javascript
const text=console.log;
function costs(word) {
  let windows=[], v=0;
  for(let i=0;i<word.length;i++)
    if(word[i]==='1') windows.push([[i,i+1,i+2],v]); else v^=1;
  const m = word.length+2, pow=Array.from({length:m},(_,j)=>3**j), cache=new Map();
  function f(state, optimal, phase=0) {
    const key=4*state+(optimal ? 3 : phase);
    if(cache.has(key)) return cache.get(key);
    const a=pow.map(q=>Math.floor(state/q)%3), candidates=new Set();
    for(const [J,b] of windows)
      if(!J.some(j=>a[j]===b+1)) for(const j of J) if(!a[j]) candidates.add(j);
    let result=0;
    if(candidates.size) {
      result=Infinity;
      for(const j of [...candidates].sort((x,y)=>optimal ? x-y : (x+phase)%3-(y+phase)%3 || x-y)) {
        result=Math.min(result,1+(f(state+pow[j],optimal,phase)+f(state+2*pow[j],optimal,phase))/2);
        if(!optimal) break;
      }
    }
    cache.set(key,result);
    return result;
  }
  return [(f(0,false,0)+f(0,false,1)+f(0,false,2))/3,f(0,true)];
}
let savings=0, rows=[];
for(let d=1;d<=8;d++) {
 let r={d,count:0, coeff:0};
 for(let x=0;x<2**d;x++) {
   let w=x.toString(2).padStart(d,'0');
   if(w[0]!=='1'||w[d-1]!=='1'||w.includes('00')) continue;
   const [left,best]=costs(w);
   r.count++; r.coeff+=(left-best)/2**(d+4);
 }
 rows.push(r);savings+=r.coeff;
}
text({rows,savings,newConstant:1.680806987316-savings});
function scanRate(s, phase){
 const banks=Array.from({length:s},()=>[]);
 let id=0;
 for(let a=-s+1;a<s;a++)for(let d=2;d<=s;d++){
   if(d===s){const residue=(a+phase+6)%3;if(residue>phase || (residue===phase && a>=0))continue;}
   for(let k=0;k<s;k++)if(a<=k&&k<a+d)banks[k].push(id);
   id++;
 }
 if(s===2)return 1;
 let sum=0;
 for(let m=1;m<(1<<s);m++){
   let seen=new Set(),sets=[], count=0;
   for(let k=0;k<s;k++)if(m>>k&1){
     let S=new Set(banks[k]);count++;
     let after=[];
     for(let t of sets){
       if([...t].some(x=>S.has(x)))for(let x of t)S.add(x);else after.push(t);
     }
     after.push(S);sets=after;
     for(let x of S)seen.add(x);
   }
   sum+=(count%2?1:-1)*2**(sets.length-seen.size);
 }
 return sum;
}

const byResidue=[0,1,2].map(p=>scanRate(3,p));text({byResidue,mean:byResidue.reduce((a,b)=>a+b)/3});
```
