# Smallest spans for the three-prime minimum obstruction

The [four-mark obstruction](./hardy-vandermonde-layer-two-prime-simultaneous-minima.md) uses three perfect matchings of K4 for the positive pair valuations at 2,3,5, with probability 1/2 of missing each mark. Its minimum span is **8** when one only prescribes positive valuations, and **38** when every positive valuation at the three selected primes must equal exactly one.

* The unique sorted normalized span-8 board is (0,3,5,8). The matching at 2 consists of distances 8 and 2, at 3 of distances 3 and 3, and at 5 of distances 5 and 5. Any two designated primes still achieve both separate zero minima, while the least common price at these three primes is log 3.
* At span 38 the two sorted normalized solutions with unit valuations are (0,3,5,38) and its reflection (0,33,35,38). On the first board the three matching distance pairs are (38,2), (3,33), (5,35), respectively. Their positive valuations at their designated primes are all one. The least *designated* common price is log 2, while allowing all primes makes it (1/2)log 76.

The price calculation needs no optimization search. On four vertices, a pair law having identical marginal 1/2 at every vertex has equal masses on opposite edges. (Subtract the sum of the degree equations at two endpoints from that at the complementary pair.) Hence every such law is a mixture of the three laws that are uniform on a perfect matching. Each pure law buys the geometric mean of the two edge prices in multiplicative units, i.e. the arithmetic mean of their logged prices. In particular every proper pair of registers can read zero together by choosing the third matching.

## Minimality replay

Translate the smallest mark to zero and sort. A minimum up through either displayed upper witness must be of the form (0,a,b,c) with 0<a<b<c≤38. Label the six pairs in lexicographic order; the only perfect-matching masks are 33,18,12. The following finite comparison verifies the full claims, including uniqueness up to reflection:
```js
function least(unit){
  let best=Infinity, boards=[];
  for(let c=3;c<=38;c++)for(let b=2;b<c;b++)for(let a=1;a<b;a++){
    if(c>best)continue;
    const x=[0,a,b,c],ms=[];let ok=true;
    for(const p of [2,3,5]){
      let j=0,m=0;
      for(let u=0;u<4;u++)for(let v=u+1;v<4;v++,j++){
        const d=x[v]-x[u];if(d%p)continue;
        if(unit&&d%(p*p)===0)ok=false;
        m|=1<<j;
      }
      if(![33,18,12].includes(m))ok=false;
      ms.push(m);
    }
    if(!ok||new Set(ms).size!==3)continue;
    if(c<best){best=c;boards=[];}
    boards.push(x);
  }
  return [best,boards];
}
if(JSON.stringify([least(false),least(true)])!==
   '[[8,[[0,3,5,8]]],[38,[[0,3,5,38],[0,33,35,38]]]]')throw Error("replay");
```

## Fibonacci dictionary: a structural family, not a coincidence of labels

The span-8 member is the first example of a simple parallelogram construction. If a<b are coprime odd integers each with an odd prime divisor, on (0,a,b,a+b) the opposite distance pairs are (a,a), (b,b), (a+b,b−a). An odd prime dividing a hits only the first matching: it cannot divide b or either b±a. A prime dividing b hits only the second. Prime 2 hits precisely the last. For consecutive Fibonacci numbers a=F_n,b=F_(n+1) with n≡1 mod 3, n≥4, the hypotheses hold, so this creates infinitely many distinct register triples on the same four-mark pattern. Because b/a>√2 for n≥4, the smallest all-prime common price is log a, and grows without bound. The 3,5,8 Fibonacci relation supplies the equal opposite distances and the reading at 2 at the same time.

These are examples in the ordinary marked Vandermonde layer model, not statements about arithmetic realization of the source height clause.
