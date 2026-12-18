# Depth 46 remains sharp after one lower inverse plus

Combine the [two-marked-endpoint depth-46 wheel](https://github.com/eliottcassidy2000/math/blob/cb430ef4918110e645a5ad3ef596f3f9adaa6617/research/gilbreath-fully-marked-minimum-inverse-wheel-13-depth-46.md) with the [one-lower-plus register](https://github.com/eliottcassidy2000/math/blob/3b964ca9cb876a24352ece42f47a693d006b1bfb/research/littlewood-gilbreath-single-lower-sign-and-seven-anchored-wheel-phases.md). For the unscaled minimum fragmented driver, allow arbitrary top signs and **at most one** additional plus below that row. The largest depth not excluded for all-prime labeling is still **46**. At that depth the enlarged family has four words on the endpoint-anchored wheel through 13; one is then rejected by 17. The remaining three are fully admissible translation families, not simultaneous or consecutive-prime witnesses.

## Exact finite automaton

A single lower plus below row 1 is impossible: it makes the next forced subtraction negative. A row-1 plus at step $f$ adds the frozen increment $C=2^{d-f}$ to all subsequent top-sign step sizes. With initial $h=2^d+1$, test units at both $x$ and $x+2h$. When the step is $j$, set $D=2^{d-j}$; use $D$ in the unflipped state and $D+C$ in a flipped state. On each sign, update $h$ to $h\pm D$ (or $h\pm(D+C)$), move $x$ down by twice the new $h$, and require a unit. A previously unflipped state may enter the pool with mark $C=D$ immediately after the move. Pools with the same $C$ merge. The calculation is mod 15015, where the powers of two have period 60. Dropping height positivity and allowing a flip even on the final step only enlarges these phase-exclusion sets.

All 60 phases of this enlarged wheel empty by move 51. For depths 47 through 55 the actual per-phase empty times are
```
depth 47 48 49 50 51 52 53 54 55
time  29 40 41 33 37 47 35 33 35
```
Even possible small-prime exceptions do not reopen these depths. Every half-gap is odd, so the odd labels alternate residue modulo 4. The five odd primes at most 13, in increasing order, are $3,5,7,11,13$; because 7 and 11 have the same residue, at most four of the five can appear in the small-prime prefix. The remaining suffix from the right thus contains at least $d-3$ labels and forces the two initial units and $d-5$ moves. All the recorded empty times are at most $d-5$, including equality at depth 52. At all greater depths $d\ge56$, $d-5\ge51$. This argument needs no large lower bound on the integer half-gaps, which would be unsafe after a flip.

## Witnesses and scope

At depth 46, retain positive integer half-gaps and allow a row-1 flip only when that row exists. Words use 1 for plus and 0 for minus. All four have the same initial left residue 9622 mod 15015:

| Extra plus step | Top word | Obstruction after 13 |
|---|---|---|
| none | `101001011010010101001010101010101011110100000` | none |
| 43 | `101001011010010101001010101010101011110110011` | 17 |
| 44 | `101001011010010101001010101010101011110101000` | none |
| 44 | `101001011010010101001010101010101011110101001` | none |

The direct translation test only needs primes through 47, as there are 47 labels. The extra sign therefore adds two admissible continuations, not extra depth. This is a parallel case to the [marked tournament seam inverse](https://github.com/eliottcassidy2000/math/blob/6585c8bc62d58fa2abb0911fa5bda75615bc888c/05-knowledge/results/session325_absolute_cut_overlap_20261114/BINARY_SEAM_INVERSE.md): keeping a branch mark changes which lifts survive without necessarily changing the sharp boundary. Multiple lower pluses, scaling, and actual consecutive-prime occurrence remain separate.

## Independent exact replay
```js
function run(M,lo=0,hi=60,L=160){
  const gcd=(a,b)=>b?gcd(b,a%b):a,U=new Uint8Array(M);for(let i=0;i<M;i++)if(gcd(i,M)===1)U[i]=1;
  const P=[1];for(let i=1;i<60;i++)P.push(2*P[i-1]%M);
  function move(S,D){const B=new Set;for(const z of S){
    const h=z%M,x=(z-h)/M;
    let y=h-D;if(y<0)y+=M;let t=x-2*y;if(t<0)t+=2*M;if(t>=M)t-=M;if(U[t])B.add(t*M+y);
    y=h+D;if(y>=M)y-=M;t=x-2*y;if(t<0)t+=2*M;if(t>=M)t-=M;if(U[t])B.add(t*M+y);
  }return B;}
  const out=[];
  for(let phase=lo;phase<hi;phase++){
    const h=(P[phase]+1)%M;let A=new Set(),Pool=new Map(),max=0;
    for(let x=0;x<M;x++)if(U[x]&&U[(x+2*h)%M])A.add(x*M+h);
    let qc=1;for(;qc<=L;qc++){
      const D=P[(phase-qc%60+60)%60],Z=new Map;
      for(const [C,S] of Pool){const B=move(S,(D+C)%M);if(B.size)Z.set(C,B);}
      A=move(A,D);
      if(A.size){if(Z.has(D)){for(const v of A)Z.get(D).add(v);}else Z.set(D,A);}
      Pool=Z;if(A.size===0&&Pool.size===0)break;
    }
    out.push([phase,qc]);
  }return out;
}
function witnesses(d,M){
const gcd=(x,y)=>y?gcd(y,x%y):x, U=Array.from({length:M},(_,x)=>gcd(x,M)===1);
const ps=Array.from({length:d+1},(_,j)=>1n<<BigInt(j)), h0=ps[d]+1n;
const md=x=>Number((x%BigInt(M)+BigInt(M))%BigInt(M));
const start=[];for(let x=0;x<M;x++)if(U[x]&&U[(x+2*md(h0))%M])start.push([x,h0,"",x]);
const ans=[];
for(let f=0;f<=d-2;f++){
 let A=start, C=f?ps[d-f]:0n;
 for(let j=1;j<d&&A.length;j++){
   const D=ps[d-j]+(f&&j>f?C:0n),B=[];
   for(const [x,h,w,ini] of A)for(const b of [-1n,1n]){
     const v=h+b*D;if(v<=0n)continue;
     const y=(x-2*md(v)+2*M)%M;if(U[y])B.push([y,v,w+(b>0n?"1":"0"),ini]);
   }
   A=B;
 }
 for(const [,,,ini] of A){}
 if(A.length)ans.push([f,A.map(([x,h,w,i])=>[x,String(h),w,i])]);
}
return ans;
}
const M=15015,stats=run(M);
if(Math.max(...stats.map(x=>x[1]))!==51)throw Error("extinction");
for(let d=47;d<=55;d++)if(stats[d%60][1]>d-5)throw Error(["small prime suffix",d]);
const w=witnesses(46,M);
if(JSON.stringify(w.map(([f,rows])=>[f,rows.length]))!=="[[0,1],[43,1],[44,2]]")throw Error(w);
const pp=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47],bads=[];
for(const [f,rows] of w)for(const [,,word] of rows){
  const d=46;let h=(1n<<46n)+1n,x=0n;const z=[0n,2n*h];
  for(let j=1;j<d;j++){
    const D=(1n<<BigInt(d-j))+(f&&j>f?1n<<BigInt(d-f):0n);
    h+=word[j-1]==="1"?D:-D;x-=2n*h;z.push(x);
  }
  bads.push(pp.filter(p=>new Set(z.map(x=>Number((x%BigInt(p)+BigInt(p))%BigInt(p)))).size===p));
}
if(JSON.stringify(bads)!=="[[],[17],[],[]]")throw Error(bads);

```
