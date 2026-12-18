# The fixed minus seam can repay its five-halving deficit

The [two-band classification](https://github.com/eliottcassidy2000/math/blob/a269ae88d8962969483ea55b74d35f51746b3bcb/research/weil-collatz-two-band-every-join-sharp-signed-depth.md) gives, at depth three of the sole fresh 3x−1 seam, the parents `L=(32M+11)/9` and `R=(16M+1)/9` for M≡5 mod 36. The reverse paths from the terminal have spent eight and three halvings, respectively. The [first wider-window theorem](https://github.com/eliottcassidy2000/math/blob/6ce98907609f0938b8f3fb8ce5775eb5b89208be/research/erdos-collatz-minus-twoband-seam-sharp-three-to-five.md) retains a five-halving difference when the width is at most 256/27. Beyond that, synchronization is possible: there is an exact short-depth tradeoff.

An extension must leave all labels in [M,WM). In the table, depth includes the three original steps. Widths are strict, unattained infima for a pair of that exact depth and equal total halvings; every larger width realizes the corresponding row for sufficiently large members of its parameter class. The rows with Record=yes are the lower envelope for depth at most the listed depth.

| Depth | Sharp width infimum | Record | Left extension | Right extension | First base in the winning progression |
|---:|---:|:---:|---|---|---:|
| 4 | impossible | | | | |
| 5 | 4096/81 | yes | 21 | 44 | 77 |
| 6 | 4096/81 | | 211 | 441 | 725 |
| 7 | 16384/729 | yes | 2111 | 4222 | 1697 |
| 8 | 65536/2187 | | 22111 | 24222 | 6125 |
| 9 | 131072/6561 | yes | 221111 | 412222 | 6125 |
| 10 | 524288/19683 | | 2221111 or 4111111 | 2412222 or 4122222, respectively | 72869 or 32369 |
| 11 | 1048576/59049 | yes | 22121111 | 41212222 | 132485 |

For example, the depth-11 branch gives width approaching 17.757727 and has **19 halvings on each arm**. For the shortest branch (depth 5) the sharp width is instead about 50.567901. This result does not bound the optimal width at depths greater than eleven, or exclude any Collatz cycle. The bases represent the first in the identified progressions, not literal sightings at their unattained limiting widths.

## Exact argument and compiler

At depth 4, either one of L,R is 0 mod 3, so no paired extension exists, or both are 2 mod 3, requiring even exponents. The old odd disparity of five then cannot be erased in one round, regardless of width. In every subsequent depth in the table it is enough to use a strict width cap of 51: a pair below this cap is found in every row, so pairs above it cannot improve the infimum. All inverse exponents obey `2^a<3·51`, because `u=(2^a v+1)/3` with v≥M and u<51M. This is a bound on physical labels, not on the residue word alone.

Write M=5+36t. The depth-three affine labels are `19+128t` and `9+64t`. At each extension retain the common arithmetic cylinder `t=o+Tj`. A pair of exponents has simultaneous integer predecessors precisely on the permissible lifts `j=i mod 3`. The new cylinder is obtained by substituting `j=i+3j'`; inherited height inequalities must be checked on that same cylinder. Each label is affine, so solving `M≤u<51M` leaves a common integer interval, with no scan cutoff. Tests and comparisons below use BigInt.

For every new label the affine intercept when written directly as a function of M is positive: this holds for L,R and is preserved by the inverse maps. So each new height normalized by M decreases strictly with M. The initial vertices have max below 4M, and every valid first left extension has exponent at least two, reaching strictly above 4M. Therefore the interval's largest base, or its limiting slope if unbounded, gives the best width. The successful minimum at each listed depth comes from an unbounded cylinder with a strictly positive correction. Progressions on record rows advance M by 324, 2916, 26244 and 236196, respectively.

This uses the [marked seam count](https://github.com/eliottcassidy2000/math/blob/651440acfe32f4933195774c92c9e1b22ca7cdf3/research/collatz-marked-band-seam-exact-count-quasiperiod.md) for common residue cylinders; [ordered cooling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/collatz-ambient-topology-and-synchronized-cooling.md) to keep the total wait, not just an integral route; and the [physical-slot intersection test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md) to retain all heights on a single parameter. In particular these are not the two old 144 and 1440 seed gaps: those fixed-gap records have a different carrier. Here width is paid to erase the actual signed seam's clock disparity.

```js
function exact(cap,limit){
 const C=BigInt(cap),E=[];for(let a=1n;2n**a<3n*C;a++)E.push(2n**a);
 const floor=(n,d)=>n>=0n?n/d:-((-n+d-1n)/d),ceil=(n,d)=>-floor(-n,d);
 const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
 let S=[[19n,128n,9n,64n,0n,1n,5,[],[],[[19n,128n],[9n,64n]]]],out=[];
 for(let r=1;r<=limit;r++){
  const N=[];let best=null,hits=[];
  for(const [L,l,R,b,o,T,g,w,z,old] of S)for(let ai=0;ai<E.length;ai++)for(let bi=0;bi<E.length;bi++)for(let i=0n;i<3n;i++){
   const A=E[ai],B=E[bi],pn=A*(L+l*i)+1n,qn=B*(R+b*i)+1n;
   if(pn%3n||qn%3n)continue;
   const x=pn/3n,y=qn/3n,u=A*l,v=B*b,O=o+T*i,K=3n*T,M=5n+36n*O,V=36n*K;
   const Q=[...old.map(([p,q])=>[p+q*i,3n*q]),[x,u],[y,v]];
   let hi=null,lo=0n,bad=false;
   const lower=h=>{if(h>lo)lo=h},upper=h=>{if(hi===null||h<hi)hi=h};
   for(const [p,q] of Q){
    if(q<V)upper(floor(p-M,V-q));
    else if(q===V&&p<M){bad=true;break;}
    else if(q>V)lower(ceil(M-p,q-V));
    if(q>C*V)upper(ceil(C*M-p,q-C*V)-1n);
    else if(q===C*V&&p>=C*M){bad=true;break;}
    else if(q<C*V)lower(floor(p-C*M,C*V-q)+1n);
   }
   if(bad||(hi!==null&&hi<lo))continue;
   const G=g+ai-bi,W=[...w,ai+1],Z=[...z,bi+1];
   if(!G){
    const n=Q.map(([p,q])=>hi===null?q:p+q*hi).reduce((a,b)=>a>b?a:b);
    const d=hi===null?V:M+V*hi, d0=gcd(n,d);
    if(best===null||n*best[1]<d*best[0]){best=[n,d];hits=[];}
    if(n*best[1]===d*best[0])hits.push([String(n/d0)+"/"+String(d/d0),W.join(""),Z.join(""),String(M+V*lo),String(V),hi===null?"inf":String(hi)]);
   }
   N.push([x,u,y,v,O,K,G,W,Z,Q]);
  }
  out.push({r,states:N.length,hits});S=N;
 }
 return out;
}
const r=exact(51,8);
if(r.map(x=>x.states).join()!=="6,33,75,233,367,972,1376,3549")throw Error("states");
if(r.map(x=>x.hits[0]?.[0]||"-").join()!=="-,4096/81,4096/81,16384/729,65536/2187,131072/6561,524288/19683,1048576/59049")throw Error("widths");
if(r[7].hits.map(x=>x.join(":")).join()!=="1048576/59049:22121111:41212222:132485:236196:inf")throw Error("fixture");
```
