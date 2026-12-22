# Full actual-prime overlap simplices and sharp interval-read budgets

Extend [Weil's periodic-overlap simplex](https://github.com/eliottcassidy2000/math/blob/0877ff6ff50eb5d0ff0ffc6643d92f8ce2df2065/research/weil-gilbreath-periodic-overlap-simplex-and-parity-extinction.md) and [two-gap actual-prime fibers](https://github.com/eliottcassidy2000/math/blob/92f733414574c6d8857cadc3d722b08cf4f79fb0/research/weil-gilbreath-overlapping-two-gap-averages-and-exact-two-tape-prime-fibers.md). For overlapping **three-gap sums**, all three elements of the smallest nontrivial positive integer simplex can occur as actual consecutive-prime windows, including with identical ordered residues modulo 60 and identical entire half-gap parity triangles. Moreover, each of the three has a different apex, so **two additional contiguous-span reads are necessary and sufficient**, fixed or adaptive.

Here are three complete, independently checked simplex fibers. Half-gaps g, not full gaps, are displayed.

| Full prime residue modulus | Start | Half-gap tape | Apex |
|---:|---:|---|---:|
|12|17579|1,8,1,5,7,2|2|
|12|191531|1,2,7,5,1,8|0|
|12|366419|7,2,1,11,1,2|4|
|30|1368083|18,1,3,17,1,2|4|
|30|12404723|3,16,3,2,16,2|1|
|30|14201723|3,1,18,2,1,17|14|
|60|9849701|1,33,5,7,32|19|
|60|19130861|1,3,35,7,2|7|
|60|20582321|31,3,5,37,2|23|

The three mod-12 windows all span 48 and retain every parity bit including raw half-gap parities; they have apex zero, two, four. The mod-30 windows all span 84, but their half-gap parity differs. The mod-60 windows have identical parity at every depth, and share all overlapping three-gap sums; the full five-gap span is *not* fixed by these marks (five is not a multiple of three). On that last triple the mod-60 residue word is retained, not merely mod-30 plus an independent parity hypothesis. Its different apices separate the integer information despite all those observations. There is no claim that these interior apices describe the leading prime-2 wall.

## The one-unit simplex is a cyclic interval query problem

For an even prime-residue modulus Q=2q and window width K, write h_i=g_i+q z_(i mod K), Σ_j z_j=0, as in Weil's derivation. Set c_j=floor((min g in class j−1)/q), C=Σ c_j, and x_j=z_j+c_j. The positive fiber is exactly x≥0, Σ x=C, an integer simplex. For C=1 it consists of the K unit vectors. All of our displayed triples have C=1 and every element is realized by actual consecutive primes.

A contiguous interval of gaps of length kK+v uses each residue class k or k+1 times, with the extra classes a cyclic interval of v residues. Thus, on C=1, the exact interval sum has just two possible values (or one if v=0); after subtracting its known baseline, it asks whether the unit vector lies in the indicated cyclic interval. Any cyclic interval can be queried within a tape of length at least K if it is nonwrapping; a wrapping interval can equivalently be complemented in one period. In particular every collection of cyclic interval queries can be implemented with the same information budget.

**Exact worst-case read costs to recover the unit vector:**
```
adaptive: ceil(log2 K)
fixed: ceil(K/2), for K>=2.
```
For adaptive tests binary split the current contiguous candidate interval; the opposite inequality follows from the two outcomes per test. For fixed tests, along the K-cycle every read changes its binary answer on at most two edges. If all states are distinguishable then every cyclic adjacent pair must be separated, demanding at least K/2 reads. Achieve ceil(K/2) by taking m=ceil(K/2) length-m intervals beginning at 0,1,...,m−1, truncating/wrapping modulo K as needed. When K=2m their signatures in order are a strictly increasing initial segment of ones until the all-ones state, then a strictly decreasing suffix of ones and finally the zero state. When K=2m−1 the same pattern ends at the last singleton suffix without the zero state. All K are distinct. In both cases each chosen interval is nonwrapping (its last endpoint is at most 2m−2).

If the apex takes distinct values on the K candidates, exactly the same lower and upper budgets apply to apex identification. On the actual triples here K=3 and all three apices differ. A raw read is a singleton interval, so two raw gap heights from distinct classes also suffice. No single contiguous span read, no matter how long or where placed, can distinguish all apices. This is stronger than just exhibiting two indistinguishable tapes. The general result assumes the promised full simplex, not that every K-point simplex occurs among primes.

## Replay, including direct primality and fiber checks

```js
const A=[
[12,[[17579,[1,8,1,5,7,2],2],[191531,[1,2,7,5,1,8],0],[366419,[7,2,1,11,1,2],4]]],
[30,[[1368083,[18,1,3,17,1,2],4],[12404723,[3,16,3,2,16,2],1],[14201723,[3,1,18,2,1,17],14]]],
[60,[[9849701,[1,33,5,7,32],19],[19130861,[1,3,35,7,2],7],[20582321,[31,3,5,37,2],23]]]
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
function tri(g){let a=[g];while(g.length>1){g=g.slice(1).map((v,i)=>Math.abs(v-g[i]));a.push(g)}return a}
for(let [Q,T] of A){
 let q=Q/2,S=null,R=null,B=null,base=T[0][1],c=[0,1,2].map(j=>Math.floor((Math.min(...base.filter((_,i)=>i%3===j))-1)/q));
 if(c.reduce((s,x)=>s+x,0)!==1)throw Error("not 3 point simplex");
 let xs=new Set();
 for(let [p,g,ap] of T){
  let P=[p];for(let v of g)P.push(P.at(-1)+2*v);
  let actual=[];for(let x=p;x<=P.at(-1);x++)if(prime(x))actual.push(x);
  if(actual.join()!=P.join())throw Error("not consecutive "+p);
  let a=Array.from({length:g.length-2},(_,i)=>g[i]+g[i+1]+g[i+2]).join(),b=P.map(x=>x%Q).join(),t=tri(g),par=t.flat().map(x=>x%2).join();
  if(t.at(-1)[0]!==ap||S!==null&&a!==S||R!==null&&b!==R||Q%4===0&&B!==null&&par!==B)throw Error("marks");
  S=a;R=b;B=par;
  let x=c.map((v,j)=>v+(g[j]-base[j])/q);
  if(x.some(z=>z!==0&&z!==1)||x.reduce((s,v)=>s+v,0)!==1)throw Error("not vertex");
  if(g.some((v,j)=>v!==base[j]+q*(x[j%3]-c[j%3])))throw Error("not periodic");
  xs.add(x.join());
 }
 if(xs.size!==3||new Set(T.map(x=>x[2])).size!==3)throw Error("not full simplex");
 console.log(Q,S,R);
}
for(let K=2;K<=80;K++){
 let m=Math.ceil(K/2),sig=new Set();
 for(let j=0;j<K;j++)sig.add(Array.from({length:m},(_,s)=>+(s<=j&&j<s+m)).join(""));
 if(sig.size!==K)throw Error("interval bank "+K);
}
```

## Older mechanisms now joined

- [Sliding-clock layer census](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/shannon_sliding_clock_layers_exact_optimum_reach_and_pairing_census_20261211.md): sliding a full window keeps the departing and entering colors equal; here subtraction leaves an exact periodic difference tape.
- [Prime-cube tournament simplex metric fibers](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/circulant-tournament-prime-cube-exact-simplex-metric-fibers.md): enumerate the legal marked fiber, not merely a projected histogram; the present fiber is a positive integer simplex rather than a packet-sign orbit.
- [August support-four Macaulay scout](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/04-computation/degree_four_support4_macaulay_scout_20260803.py): weak-composition indexing and the warning that an algebraic symmetry need not preserve the physical moment chart motivate counting actual realizations of each vertex, not just using a formal equivalence.

The next problem is producing K>3 full realized simplices with more than two distinct apices, or finding actual-prime information that rules them out as candidate *leading* walls. The coarser-data obstruction is exact but local.
