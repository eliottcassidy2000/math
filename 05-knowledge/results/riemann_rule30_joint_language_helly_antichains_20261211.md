# Rule 30 joint-language obstructions grow beyond triangles

For fixed horizon P, the consecutive discrepancy reader gives a finite labeled suffix automaton. Call a family of backgrounds jointly compatible if there are arbitrarily long read words common to all of them. Minimal incompatible families have sizes **3, 4, at least 5, and at least 6** at horizons P=2,3,4,5 respectively, where “3” and “4” are exact maxima. In the five-step example, every choice of five of the six backgrounds admits a common infinite read, but all six have no common word even at width twelve. Pairwise compatibility therefore fails to capture more than a triangular obstruction.

## Reverse the roles of words and backgrounds

For a word w, let S(w) be the set of starting raw suffixes from which w has some realization. If Pre_a takes the predecessors with output label a∈{0,1}, then S(aw)=Pre_a(S(w)). This is computed before determinizing the individual outputs: either labeled transition from a starting suffix can witness membership. Both predecessor operations are monotone, so a support contained in another can be discarded forever in this recursion.

Start with the full set of backgrounds at width zero. In each round apply both predecessor operations to all current maximal supports, then discard subsets. The resulting antichain describes all feasible families at that width. The induced downsets decrease with width, because any common word can be truncated. Once successive antichains agree, this monotone recurrence certifies that all later widths agree too. By finite branching, admitting a common word of every length also admits a single infinite common read, with potentially different input realizations for the different starting backgrounds.

## Exact finite results

| Horizon | First width with final antichain | Number of maximal compatible families | Minimal incompatible witness | First failed width for witness |
|---:|---:|---:|---|---:|
| 2 | 2 | 3 | {0,6,7} | 2 |
| 3 | 8 | 16 | {10,15,16,22} | 4 |
| 4 | 13 | 160 | {16,20,25,32,44} | 9 |
| 5 | 19 | 1619 | {170,172,262,336,340,344} | 12 |

Here suffix labels are bit integers in the same convention as the [six-step reader census](https://github.com/eliottcassidy2000/math/commit/61b177e41048062cad25c95088dbb99cb0410530). Each listed deletion belongs to some final maximal support. At P=2 the maximal supports are the bitmasks 0xc2,0x81,0x7d; there are nine minimal incompatible pairs and one triple. At P=3 there are 285 minimal incompatible pairs, 45 triples, and two quadruples, and no larger ones. These counts follow by listing the minimal hitting sets of the complements of the final supports. We do not claim that the exhibited witnesses are largest at horizons 4 or 5.

## Exact replay

```js
function layers(P){
 const L=1<<(2*P-1), mask=(1<<(2*P+1))-1;
 const T=[[],[]],bit=Array.from({length:L},(_,i)=>1n<<BigInt(i));
 for(let u=0;u<L;u++)for(let b=0;b<2;b++){
   const x=2*u+b;let y=x;
   for(let t=0;t<P;t++)y^=((y<<1)|(y<<2))&mask;
   T[y>>(2*P)&1].push([bit[x&(L-1)],bit[u]]);
 }
 function pre(S,a){let B=0n;for(const [x,y] of T[a])if(S&x)B|=y;return B}
 const rows=[[bit.reduce((a,b)=>a|b,0n)]];
 for(;;){
   const A=rows.at(-1),raw=[...new Set(A.flatMap(x=>[pre(x,0),pre(x,1)]))];
   raw.sort((a,b)=>a>b?-1:a<b?1:0);const B=[];
   for(const x of raw)if(!B.some(y=>(x&y)===x))B.push(x);
   if(A.length===B.length&&A.every((x,i)=>x===B[i]))return {rows,bit};
   rows.push(B);
 }
}
const data=[[2,2,3,[0,6,7],2],[3,8,16,[10,15,16,22],4],
 [4,13,160,[16,20,25,32,44],9],[5,19,1619,[170,172,262,336,340,344],12]];
for(const [P,d,F,W,k] of data){
 const {rows,bit}=layers(P),end=rows.at(-1);
 const S=W.reduce((a,i)=>a|bit[i],0n);
 const fits=(A,x)=>A.some(m=>(x&m)===x);
 if(rows.length-1!==d||end.length!==F||rows.findIndex(A=>!fits(A,S))!==k
    ||W.some(i=>!fits(end,S^bit[i])))throw Error("certificate");
 if(P<=3){
   let H=[0n];
   for(const x of end){
     let next=[];
     for(const y of H)if(y&~x)next.push(y);else for(const b of bit)if(!(x&b))next.push(y|b);
     next=[...new Set(next)].sort((a,b)=>a<b?-1:a>b?1:0);H=[];
     for(const y of next)if(!H.some(z=>(y&z)===z))H.push(y);
   }
   const hist={};
   for(let x of H){let d=0;for(;x;x&=x-1n)d++;hist[d]=(hist[d]||0)+1;}
   if(JSON.stringify(hist)!==(P===2?'{"2":9,"3":1}':'{"2":285,"3":45,"4":2}'))throw Error("nonfaces");
 }
}
```
This is a compatibility complex for entire labeled read languages, not a statement about raw output words, statistical independence, or arithmetic descent.

## Archive draws

- [Triadic Pollock minimal-obstruction trees](https://github.com/eliottcassidy2000/math/commit/95f03004513a1a79e8ace175a8293dcdedc39da4): retain minimal failures as objects instead of averaging over pair overlaps.
- [Antichain separation of prime-head mixtures](https://github.com/eliottcassidy2000/math/commit/968331605ccdba95174ddc74a8d7d5bf7e0fa2e9): keep only inclusion-maximal compatible masks before propagating.
- [Rectangle Helly reflection](https://github.com/eliottcassidy2000/math/commit/7fdd95aefea7a0474351a77df8481b6cce3aeb7b): distinguish a high-arity witness from a claim about the exact universal cap.
