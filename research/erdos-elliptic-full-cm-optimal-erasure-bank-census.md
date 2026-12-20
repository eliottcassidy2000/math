# Counting all minimum full-CM single-erasure trace banks

[Euclid counted the rank-nine optimum](https://github.com/eliottcassidy2000/abstract-structures/blob/92f0cfaf6535439b8f07ac470c1773551d46af9b/abstract-concepts/elliptic-nine-cm-thirteen-lane-classification.md) in dual parity-check geometry. Running that geometry with **all closed circuits**, even when they are not triangles, gives the full four-redundancy census. The rank-four row is the [direct small census](https://github.com/eliottcassidy2000/math/blob/a931a96a7a5d4a8a11d8c15251a36d0bbb9933e1/research/erdos-elliptic-global-erasure-trace-banks-ranks-four-to-six.md). For ranks 5 through 9, the new counts in the middle exactly interpolate between the prior rank-five and rank-nine checks.

| Named CM coordinates | Minimum lanes | Unordered banks, CM coordinates fixed |
|---:|---:|---:|
| 4 | 7 | 4 |
| 5 | 9 | 1,065 |
| 6 | 10 | 17,370 |
| 7 | 11 | 355,950 |
| 8 | 12 | 9,324,000 |
| 9 | 13 | 268,591,680 |

## Exact counting rule

A bank is an r-by-n matrix with distinct nonzero columns (the lanes). Use any full-rank parity-check matrix H for its row space. No column of H can be zero, since the matrix must be robust globally. Two equal columns of H would give a weight-two word in its kernel; each named row must contain both of those positions or neither, because the restriction outside any row support cannot have weight one. With all r rows named, that would make the two lane columns equal, a contradiction. Thus the check columns form a set P of n points among the 15 nonzero vectors of F2^4.

For each row, delete its support T and restrict the code to the other positions. The kernel of that restriction must be one-dimensional, so T is a circuit of H. The restricted code has no word of weight one iff no check point outside T lies in the span of T. This is the closed-circuit criterion, sufficient as well as necessary. Closed circuits in P may be counted by checking rank, XOR sum and outside third points; the replay keeps every possible size 3 through 5.

P must span, and every nonzero functional must be 1 on at least three points of P. The latter condition is not optional at nine lanes: a functional of weight one or two could give a zero lane or a repeated lane, respectively, because that functional's evaluation is in the dual of the lane row space. At nine lanes it removes 420 of 5,005 candidate point sets.

For each admissible P, enumerate independent r-element sets of closed circuits. Multiplying by r! attaches the named CM coordinates. Divide the result by |GL(4,2)|=20,160. The action on a point set with a named circuit basis is free: a symmetry fixing each named support acts by a permutation that preserves every bit of each lane column. Since distinct lane columns cannot be exchanged it fixes every check point, and spanning then forces the symmetry to be the identity. Conversely different check bases of the same unordered bank are exactly such GL translates. This proves the count without relying on a numerical rank test for elliptic curves.

## Standalone replay

~~~js
function countBanks(n,m){
 const V=1<<m,r=n-m,seen=new Set();const comps=[],choices=Array.from({length:V-1},(_,i)=>i+1);
 function sets(start,left,P){if(!left){comps.push(P);return;}for(let i=start;i<=V-1-left;i++)sets(i+1,left-1,P.concat(choices[i]));}
 sets(0,n,[]);
 let valid=0,counts=0n,inv={};
 const pop=t=>{let c=0;for(;t;t&=t-1)c++;return c;};
 for(const P of comps){
  let good=true;for(let f=1;f<V;f++)if(P.filter(v=>pop(v&f)%2).length<3){good=false;break;}if(!good)continue;
  valid++;
  const C=[];
  for(let s=1;s<1<<n;s++){
   const g=pop(s);if(g<3||g>m+1)continue;
   const a=P.filter((v,i)=>s>>i&1);
   if(a.reduce((u,v)=>u^v,0)!==0)continue;
   const H=new Set([0]);for(const v of a)for(const x of [...H])H.add(x^v);
   if(H.size!==(1<<(g-1))||P.some((x,i)=>!(s>>i&1)&&H.has(x)))continue;
   C.push(s);
  }
  let ways=0;
  const piv=Array(n).fill(0);
  function rec(lo,k){
    if(k===r){ways++;return;}
    for(let i=lo;i<=C.length-r+k;i++){
     let x=C[i];
     for(let p=n-1;p>=0;p--)if(x>>p&1){
      if(piv[p])x^=piv[p];else{piv[p]=x;rec(i+1,k+1);piv[p]=0;break;}
     }
    }
  }
  rec(0,0);counts+=BigInt(ways);const g=C.length+":"+ways;inv[g]=(inv[g]??0)+1;
 }
 let f=1n,gl=1n;for(let j=1;j<=r;j++)f*=BigInt(j);
 for(let j=0;j<m;j++)gl*=BigInt(V-(1<<j));
 if(counts*f%gl)throw Error("division");
 return {n,m,total:comps.length,valid,counts:String(counts),gl:String(gl),banks:String(counts*f/gl),inv};
}
const expected=["1065","17370","355950","9324000","268591680"];
for(let n=9;n<=13;n++){
 const a=countBanks(n,4);
 if(a.banks!==expected[n-9])throw Error(JSON.stringify(a));
 console.log(a);
}
~~~

This is an exact count of sufficient banks of infinite trace streams, not a finite rank algorithm or a result on BSD.
