# Shortest certificates for tall Lucas bands by two parity thresholds

Read [interval seam tomography](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/interval-polynomial-cut-tomography.md), [raw-mark worst-case costs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/lucas-interval-veto-and-raw-probe-complexity.md), and [pair-path known-word certificates](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/lucas-pair-path-certificates-and-parity-eligibility.md). Use [Fermat's middle threshold](https://github.com/eliottcassidy2000/math/commit/2fadb155210ea19b95a322798dd16a367da429b2) and [the recent four-state read order](https://github.com/eliottcassidy2000/math/commit/62bfb263c76a373086b1fa0ecbbd2dc786649712) to separate the mark-completion question from the read order. We know the actual word and minimize the cost of disclosing marks sufficient to certify its apex **against all admissible completions of the undisclosed bits**. Fixed parity and cap three are assumed.

## The wing question is a monochromatic rectangle

Write n=a+m with interval length a≥m, and let S be the K submasks of m, in increasing order; in fact the argument works for any nonempty set of starts in [0,m] containing both endpoints. The common core is [m,a), and the two wings have m marks each. Read each wing from the core outward. If the first zero is at index j (sentinel j=m for no zero), the lower rank u from the left is the number of starts strictly below m−j, and the upper rank v from the right is the number of starts at most j. The surviving starts are an interval of ranks, so the wing function is
```
f(u,v) = [v>u and v−u is odd].
```
Multiply this by the AND of all common-core marks. After partial disclosures the ranks still possible on the two wings vary independently. Thus a wing certificate is exactly a monochromatic rectangle U×V in this Boolean matrix.

**Rectangles of ones.** All possible u must have one fixed parity, all v the opposite parity, and max U<min V. This is equivalent to one common separating threshold plus the parity choice.

**Rectangles of zeros.** For each parity p∈{0,1}, every v of parity 1−p must be ≤ every u of parity p. Equivalently, choose two thresholds τ_p in {0,…,K+1} and require
```
u ≥ τ_p for u of parity p;          v ≤ τ_p for v of parity 1−p.
```
If no u of parity p is possible, choose τ_p=K+1. Otherwise take τ_p to be the minimum such u. This witnesses sufficiency and necessity; two independent parity thresholds replace enumeration of arbitrary rectangles.

## Cheapest wing restriction in one pass

For a given allowed-rank set, choose the position of the first **revealed** zero, or the sentinel if no zero is revealed. It must have an allowed rank, and prior forbidden-rank positions must be revealed as actual ones. If a prior forbidden position is actually zero, the tentative choice cannot work. All other reveals are unnecessary. Scan from the core, accumulating the costs of forced one marks, testing the current actual zero as an allowed stopping position and stopping the scan at a forbidden actual zero. A first zero not explicitly revealed at a position before the stop may still occur in a completion, but all such possibilities are allowed by construction.

Testing every one-rectangle or zero-rectangle threshold choice is O(n+m(K+1)²) time, including the core check; ranks may be tabulated by cumulative counts of S. Nonnegative reveal weights work unchanged. For a hot actual input reveal every common-core mark and run the one-rectangle procedure. For a cold actual input either expose a cheapest actual zero in the core, or, if the actual wings give zero, certify the zero rectangle and skip the core. Choose the cheaper option. An empty core is allowed. This recovers an actual set of revealed sites, not just an optimal count.

## The 42-site chart

For a=36,m=6 the common core has 30 marks. If one core mark is zero a single reveal suffices in the unit-cost model; the earlier prime certificate has six such marks. If the entire core is on, the exact distribution over its 4,096 possible wing words is:

| Apex high bit | Shortest whole-cone certificate | Wing words |
|---|---:|---:|
| 0 | 2 | 3,888 |
| 0 | 5 | 24 |
| 0 | 6 | 9 |
| 0 | 8 | 1 |
| 1 | 37 | 96 |
| 1 | 38 | 72 |
| 1 | 39 | 6 |

For an independent check, compress each pair of adjacent marks in either wing to its AND. Certifying an AND costs two if its value is one, one if zero; any reveal short of fixing the AND leaves that block independent and free. On the six AND variables the wing is ABC⊕BCD⊕CDE⊕DEF. Enumerating possible certificates on those six blocks with the correct weights gives the same answer for every one of the 4,096 inputs. In particular even the hardest known-word certificate has 39 marks, compared with the 42 needed to *learn* the apex in the worst case. The four-state streaming implementation and the one-mark pinned prime certificate are still different interfaces. This neither improves the prime tape length nor assumes that the marks on a prime cone are independent.

## Replay

```js

function wings(L,R){
 const m=L.length,S=Array.from({length:m+1},(_,i)=>i).filter(i=>(i&m)===i),K=S.length;
 const U=Array.from({length:m+1},(_,i)=>S.filter(j=>j<m-i).length);
 const V=Array.from({length:m+1},(_,i)=>S.filter(j=>j<=i).length);
 const first=A=>A.indexOf(0)<0?m:A.indexOf(0);
 const u=U[first(L)],v=V[first(R)];
 function cost(A,K,ok){
  let c=0,best=Infinity;
  for(let i=0;i<=m;i++){
   const good=ok(K[i]);
   if(i===m){if(good)best=Math.min(best,c);break;}
   if(!A[i]&&good)best=Math.min(best,c+1);
   if(!good){if(!A[i])break;c++;}
  }
  return best;
 }
 let best=Infinity,h=+(v>u&&(v-u)%2===1);
 if(h){
   for(let k=0;k<K;k++)for(let p=0;p<2;p++)
     best=Math.min(best,cost(L,U,x=>x%2===p&&x<=k)+cost(R,V,y=>y%2!==p&&y>k));
 }else for(let s=0;s<=K+1;s++)for(let t=0;t<=K+1;t++){
   const B=[s,t];best=Math.min(best,cost(L,U,x=>x>=B[x%2])+cost(R,V,y=>y<=B[1-y%2]));
 }
 return [h,best];
}
const bit=(x,i)=>x>>i&1;
const wingWord=(x,m)=>[Array.from({length:m},(_,i)=>bit(x,i)),Array.from({length:m},(_,i)=>bit(x,i+m))];

const direct=x=>[7,14,28,56].reduce((h,M)=>h^+((x&M)===M),0);
const pop=x=>x.toString(2).replaceAll("0","").length;
const brute=Array.from({length:64},(_,word)=>Array.from({length:64},(_,M)=>{
 for(let x=0;x<64;x++)if((x&M)===(word&M)&&direct(x)!==direct(word))return false;
 return true;
}));
const P=Array.from({length:2},()=>Array(13).fill(0));
for(let x=0;x<4096;x++){
 const [h,c]=wings(...wingWord(x,6));P[h][c]++;
 let y=0;
 // L is read from the core outward; its paired block order is reversed.
 for(let j=0;j<6;j++){const j2=j<3?2-j:j;if((x>>(2*j2)&3)===3)y|=1<<j;}
 if(h!==direct(y))throw Error("wing value");
 let best=Infinity;
 for(let M=0;M<64;M++)if(brute[y][M])best=Math.min(best,pop(M)+pop(M&y));
 if(c!==best)throw Error("independent optimum");
}
if(P[0][2]!==3888||P[0][5]!==24||P[0][6]!==9||P[0][8]!==1||
   P[1][7]!==96||P[1][8]!==72||P[1][9]!==6||P.flat().reduce((a,b)=>a+b,0)!==4096)
 throw Error("certificate census");

```
