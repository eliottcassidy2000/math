# Five switches shorten to span 420; six force one baseline

At the [first viable depth 13](https://github.com/eliottcassidy2000/math/blob/60edd81882783ce1e8df2162c369087b00132851/research/weil-gilbreath-adjacent-switch-depth-law-and-six-switch-wheel.md), allow independent adjacent swaps with one positive even contrast C but with different pair baselines. Require every first-fold cell for every switch word to lie in {0,C}. This is the binary-foldable expansion suggested by the [four-switch ramp of span 222](https://github.com/eliottcassidy2000/math/blob/81637f2d0f668b0962b44d2305824de877351b2a/research/hadamard-gilbreath-four-switch-two-baseline-span222.md). The exact minimum **five-switch** wheel-admissible span falls from 1308 to **420**. The **six-switch** minimum remains **1368**, even in the expanded class. Both statements hold for individual admissibility and for a common phase; neither asserts actual primes.

## Local rules give an exhaustive compiler

An entity is a fixed gap f or a switchable pair (a,a+C). Two neighboring switch entities must have equal baselines: otherwise one of |a−b|, |a−b+C|, |a−b−C| is outside {0,C}. A fixed gap next to a switched entity must be one of that entity's two values. Two fixed gaps must differ by 0 or C. These conditions are sufficient as well as necessary since they check every first-fold adjacency. In particular all the gap values differ by multiples of C. Write them as b+C·j, where b is the smallest gap and the integer levels j are nonnegative. Dividing the first fold by C gives precisely the first XOR differences of the levels mod 2. All later rows therefore retain the same Pascal parity rule: each swap toggles the apex exactly when its marked edge crosses the binary stencil boundary.

Depth 13 has the six disjoint candidate edges 1,3,5,7,9,11. With all six used, every pair touches the next, so all six must have the same baseline. Both end gaps must come from that pair's palette. This proves the six-switch rigidity before checking primes. With five used, omit one of the six edges and enumerate compatible entity levels by starting at zero, using the local increments −1,0,1 allowed by the four adjacency types, and subtracting the minimum at the end. This gives finitely many level templates independent of b,C. If Z is the weighted sum of their gap levels (including both sites of every pair), the span is exactly 14b+CZ, bounding both positive even parameters under a proposed cutoff.

## The four minimizing five-switch charts

Every winner has b=6, C=24, and uses only the levels 0 and 1 as entity baselines. One chart and its reversal have 120 shared wheel phases modulo 9699690; the other chart and its reversal have 42. In the following notation [a,a+C] means one switchable pair, not two fixed gaps:

```
30 [30,54] [30,54] [30,54] 30 6  [6,30] [6,30] 30
30 [30,54] [30,54] [30,54] 30 30 [6,30] [6,30] 6
```

The union of the potential retained sites has 20 offsets for five switches and 21 for six; so only primes through 19 can obstruct a common phase. Individual words have 15 offsets; checking the same prime list also decides individual admissibility. The replay below exhausts both comparisons. In addition, exact iterated differences on all 128 five-switch minimizing words and all 64 six-switch words give the predicted parity apices. The two five-switch banks have apices 0 and 24; they share every four-gap marginal, regardless of which common wheel phase is selected.

```js
const search=(k,max)=>{
 const E=[1,3,5,7,9,11],P=[2,3,5,7,11,13,17,19], out=[];let common=Infinity,indiv=Infinity,b1=[],b2=[],n=0;
 const wheel=V=>P.every(p=>new Set(V.map(x=>x%p)).size<p);
 for(let mask=0;mask<64;mask++){
  if(mask.toString(2).replaceAll("0","").length!==k)continue;
  const L=E.filter((_,i)=>mask>>i&1),S=new Set(L),T=[];
  for(let i=0;i<14;i++){const p=+S.has(i);T.push(p);i+=p;}
  function visit(a){
   if(a.length<T.length){
    const j=a.length,p=T[j-1],q=T[j],v=a[j-1];
    const del=p?(q?[0]:[0,1]):(q?[-1,0]:[-1,0,1]);
    for(const d of del)visit([...a,v+d]);
    return;
   }
   const l=Math.min(...a),A=a.map(v=>v-l);let z=0;const roots=[0],mid=[];
   for(let j=0;j<A.length;j++){
    if(T[j]){mid.push([z+A[j],z+A[j]+1]);z+=2*A[j]+1;}
    else z+=A[j];
    roots.push(z);
   }
   for(let c=2;14+c*z<=max;c+=2)for(let b=2;14*b+c*z<=max;b+=2){
    const span=14*b+c*z;if(span>indiv&&span>common)break;
    const R=[0],M=[];let x=0;
    for(let j=0;j<T.length;j++){
     const g=b+c*A[j];
     if(T[j]){M.push([x+g,x+g+c]);x+=2*g+c;}else x+=g;
     R.push(x);
    }
    if(x!==span)throw [x,span];
    n++;
    const d={L,T,A,b,c,span,R,M};
    if(wheel([...R,...M.flat()])){
     if(span<common){common=span;b2=[]}b2.push(d);
     if(span<indiv){indiv=span;b1=[]}if(span===indiv)b1.push(d);
    }else if(span<=indiv&&Array.from({length:1<<k},(_,w)=>w).every(w=>wheel([...R,...M.map((p,j)=>p[w>>j&1])]))){
     if(span<indiv){indiv=span;b1=[]}b1.push(d)
    }
   }
  }
  visit([0]);
 }
 return {k,n,indiv,common,b1:b1.filter(x=>x.span===indiv),b2:b2.filter(x=>x.span===common)};
};
for(const [k,span,count] of [[5,420,4],[6,1368,1]]){
 const q=search(k,span);
 if(q.indiv!==span||q.common!==span||q.b1.length!==count||q.b2.length!==count)throw Error(k);
}
```

The route combines the [Pascal matching atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6a88ab173543e68aeda419d6eac1ac32b0ab34af/abstract-concepts/gilbreath-pascal-boundary-matching-depth-law.md), the earlier four-switch ramp transfer, and the [marked prime-wheel / reset rule](https://github.com/eliottcassidy2000/math/blob/d6c3e077145f8f31cc540d59bd4bda6d1fb54dd1/research/hardy-gilbreath-full-range-reset-prime-wheel.md): none of the three allows replacing a marked condition by a count. The finite next test is to sieve the four shorter charts in their eligible phases. The structural next test is to permit nonbinary first-fold values while still forcing apex parity.
