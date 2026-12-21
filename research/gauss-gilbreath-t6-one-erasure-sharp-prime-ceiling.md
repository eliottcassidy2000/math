# A prime ceiling of 31 is sharp for twenty one-erasure anchors

Keeps [Hardy's complete unanchored wheel and actual transcript model](hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md). [Euclid](euclid-gilbreath-t6-anchored-one-erasure-exact-twenty.md) obtained the twenty-read optimum in the larger catalog of primes through 97. The twenty-read optimum first becomes attainable **at ceiling 31**. At that ceiling there are four optimal banks for the two overlapping panels, and 4695143071606620272640000 optimal global banks in the catalog of distinct (site, prime) reports. This is one flagged erasure, not a wrong value or loss of every read at one site.

Each isolated panel needs two reports, and both must individually determine the apex since either can be erased. At ceiling 31 their numbers of individually sufficient reports, in panel order, are 116,65,89,32,30,78,10,39. Here is a working pair per panel:
```
185797: 185543/3, 185551/3
361213: 360803/3, 360817/3
407401: 407359/3, 407369/3
790529: 790277/3, 790277/5
1053617: 1053617/3, 1053617/5
1240559: 1240271/3, 1240511/3
1302017: 1301957/3, 1301957/5
1446761: 1446703/3, 1446713/3
```

Hardy's unique clean two-report bank at ceiling 31 precludes a robust three-report bank: all three of its constituent pairs would have to be clean. For a four-report bank, test every one of its triples. Among the 290 available overlap reports there are four solutions:
```
435679/17, 435733/17, 435679/31, 435733/31
435733/17, 435679/19, 435679/31, 435733/31
435679/17, 435733/19, 435679/31, 435733/31
435679/19, 435733/19, 435679/31, 435733/31
```
In plainer terms, both shared sites 435679 and 435733 need their mod-31 reports, and each needs one further report, mod 17 or mod 19 independently. Every solution uses prime 31; consequently ceiling 29 cannot attain twenty reports even if every isolated panel still attains two. The global count is four times the product of eight binomial counts because the panel regions are disjoint.

## Replay
Append the following after the line defining endpoint in [Hardy's replay](hardy-gilbreath-hundred-panels-anchor-prime-ceiling-frontier.md), instead of the original census. A clean triple is the union of its three pair-rejection masks. This includes inconsistent same-prime phases as well as individual vetoes. The all-triples condition is exactly the erasure condition.
```js
const multi=(C,bad,x,p)=>{let j=C.indexOf(x);return bad.every(z=>z.some(a=>(x-z[j]+a)%p===0));};
const restCounts=rest.map(({C,bad})=>C.filter(x=>multi(C,bad,x,3)));
const score=U.length, triples=new Set(), works=(a,b,c)=>triples.has((a*score+b)*score+c), K=(a,b,c,d)=>[a,b,c,d].reduce((x,y)=>x*score+y);
for(let c=0;c<score;c++)for(let b=0;b<c;b++)for(let a=0;a<b;a++)if((J(a,b)|J(a,c)|J(b,c))===full)triples.add((a*score+b)*score+c);
const fours=[];
for(let z of triples){
 const c=z%score,b=Math.floor(z/score)%score,a=Math.floor(z/score/score);
 for(let d=c+1;d<score;d++)if(works(a,b,d)&&works(a,c,d)&&works(b,c,d))fours.push([a,b,c,d]);
}
const B=rest.map(({C,bad})=>primes31.reduce((n,q)=>n+C.filter((x,j)=>bad.every(z=>z.some(a=>(x-z[j]+a)%q===0))).length,0));
const exact=fours.map(x=>x.map(endpoint));
if(exact.length!==4||B.join()!=="116,65,89,32,30,78,10,39")throw Error("census");
console.log(B,exact);
```

The [mod-5 protection problem](gauss-gilbreath-protected-mod-five-vetoes-three-erasures.md) also needs exact failure locations but protects checks, not phase values. The [Frobenius coset orbitals](gauss-frobenius-tower-coset-action-block-chain.md) illustrate how a coarse rank can preserve the hierarchy while losing the exact labeled seams. The [Selfridge bank](gauss-selfridge-alias-pool-rectangles-sharp-fault-budget.md) uses separate rectangle queries and needs its own fault model. None of these is an infinite leading-wall result.
