# A total and a cap determine the sharp signed range of a Gilbreath rib

This is a compression of the ordered-fold problem, not a prime-distribution assertion. It complements [the two branch ceilings](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md) and [the first-seam residue test](https://github.com/eliottcassidy2000/math/blob/58f35da7f5fb60d6af378bb258fbe718f5608aff/research/gilbreath_first_hot_rib_seam_residue_alias_20261214.md). Keep the fold residue and one oriented integer index, then forget the *order* and retain the sum and maximum of the driver word.

## Exact single-rib relaxation

The seed is B=mq+r, where q≥0 and 0<r<m. Each driver is m times an integer in [0,K], for K≥1, and the drivers' divided sum is S. The number and order of drivers are unknown. If a model supplies a length, the following set is still an upper enclosure; we do not assume every witness has that length.

Put an oriented coordinate i on the line m i+r, so the height is |m i+r| and i starts at q. With divided driver t, the exact update is i↦i−t for i≥0 and i↦i+t for i<0. This follows by multiplying the unsigned subtraction by the old sign, then retaining the sign of the oriented value. Here are all possible final i:

- If S≤q, exactly q−S (and no reflection).
- If S≥q+1, exactly the integers in
```
[max(q−S,−K), min(K−1,S−q−2)]
```
congruent to q−S modulo 2.

Before the first sign change the coordinate decreases by the partial sum, so the first negative value costs at least q+1. Every subsequent value lies in [−K,K−1]: crossing from 0 or farther right cannot go below −K, crossing from −1 or farther left cannot exceed K−1, and steps without crossings only move toward the sign boundary. Since each step costs its movement in units, the universal lower endpoint is also q−S. If a final coordinate is nonnegative after a crossing, travel from at most −1 costs at least i+1 more after the initial q+1. This gives the upper endpoint S−q−2 (automatic if i<0). Each update changes parity by its driver.

Conversely take q unit steps to reach 0. For a target i<0 a jump of length −i reaches it directly. For i≥0, first jump by 1 to −1 and then by i+1 to i, both allowed. Insert as many loops 0→−1→0 as necessary before the final route. The endpoint bounds give sufficient budget and the parity condition makes the unused budget an even number. K=0 is the trivial identity case with S=0. Thus the interval is sharp given **only** the declared relaxation. A fixed first driver can be executed exactly before applying it. If the first-step oriented coordinate is negative, negate the signed value and change the representative r to m−r so it starts with nonnegative index.

## Combine two ribs in a fixed number of arithmetic operations

Split each oriented interval at 0. Taking absolute height makes each half an arithmetic progression of step 2m (or a singleton). Subtract each of the at most four pairs of progressions: the difference is another progression of step 2m between the endpoint differences, because the integer coefficient intervals have no holes. Splitting at 0 and taking absolute value once more gives at most eight progressions. Thus one can decide exact singleton, possible binary, or necessarily orange for the two-independent-driver relaxation without listing the allowable heights. For actual primes both drivers come from the *same* interior gap word in opposite orders; using independent ranges is an enclosure. The replay below enumerates the small ranges only as an independent check.

## Actual prime check

For complete maximal runs of length at least two through two million, stipulate exterior primes above 2m and use classes a=1 for m=3,5,7 and a=7 for m=15. Read the sum S and maximum K of the actual driver list on each side. The table counts certificates that the first seam is orange, and exact reconstructions when the independent range is a singleton. The extra first-driver read is not used for the middle two columns.

| m | Runs | Residue-only orange | Total-and-cap orange | Total-and-cap exact | Exact with first driver |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 19,035 | 0 | 4,884 | 7,409 | 15,205 |
| 5 | 5,418 | 0 | 2,809 | 3,498 | 5,228 |
| 7 | 1,975 | 279 | 1,185 | 1,437 | 1,950 |
| 15 | 543 | 290 | 389 | 518 | 543 |

Thus on this particular mod-30 sample the compressed read by itself certifies all 389 genuinely orange meetings. That is only a finite finding, not a universal inference. For example the consecutive-prime word 801197 | 801217, 801247, 801277 | 801289 gives half-gaps (10,15,15,6). The residue-only test has floor one. Each side has S=K=1; the two final values are forced to be 5 and 9, giving seam 4. No order of tolls was needed. This example and the fixed-length caveat distinguish the result from a claim about hypothetical arbitrary prescribed prime tuples.

The replay tests 44,640 signed interval parameters against a direct sum-indexed automaton, plus 26,971 actual prime packets. The proof concerns the seam at a marked run, not how the prime-3 wall attaches to the marked runs.

```js
function possible(q,S,K){
 if(S<=q)return [q-S];
 const lo=Math.max(q-S,-K),hi=Math.min(K-1,S-q-2),out=[];
 for(let i=lo+((lo-q+S)&1);i<=hi;i+=2)out.push(i);
 return out;
}
function brute(){
 let n=0;
 for(let q=0;q<=30;q++)for(let K=1;K<=12;K++){
  const F=[new Set([q])];
  for(let S=1;S<=120;S++){
   const Z=new Set();
   for(let t=1;t<=Math.min(K,S);t++)for(const v of F[S-t])Z.add(v+(v<0?t:-t));
   F.push(Z);const A=possible(q,S,K);
   if(A.length!==Z.size||A.some(v=>!Z.has(v)))throw Error([q,K,S,A,[...Z]]);
   n++;
  }
 }
 return n;
}
function replay(limit){
 const C=new Uint8Array(limit+1),P=[];for(let i=2;i<=limit;i++)if(!C[i]){P.push(i);if(i*i<=limit)for(let j=i*i;j<=limit;j+=i)C[j]=1;}
 const out=[];
 for(const [m,a] of [[3,1],[5,1],[7,1],[15,7]]){
  let n=0,phase=0,cap=0,total=0,exact=0,fix=0,fixExact=0,ex=null;
  const dist=x=>{x=(x%m+m)%m;return Math.min(x,m-x);};
  for(let i=1;i<P.length-1;i++)if(P[i]%(2*m)===a&&P[i-1]%(2*m)!==a){
   let j=i;while(j<P.length&&P[j]%(2*m)===a)j++;if(j===P.length)break;
   if(j-i>=2&&P[i-1]>2*m){
    const W=P.slice(i-1,j+1),g=W.slice(1).map((p,k)=>(p-W[k])/2);
    let s=[0,0],b=[g[0],g.at(-1)],B=b.slice(),K=[0,0],D=g.slice(1,-1);
    const first=[D[0],D.at(-1)];
    while(D.length){
     for(let k=0;k<2;k++){const w=D[k?D.length-1:0]/m;K[k]=Math.max(K[k],w);s[k]+=w;b[k]=Math.abs(b[k]-w*m);}
     D=D.slice(1).map((x,k)=>Math.abs(x-D[k]));
    }
    const actual=Math.abs(b[0]-b[1]);
    function vals(seed,S,k){const r=seed%m;return possible((seed-r)/m,S,k).map(i=>Math.abs(i*m+r));}
    const V=B.map((u,k)=>vals(u,s[k],K[k]));
    const F=B.map((u,k)=>vals(Math.abs(u-first[k]),s[k]-first[k]/m,K[k]));
    if([V,F].some(A=>A.some((x,k)=>!x.includes(b[k]))))throw Error("actual missing");
    const cross=A=>new Set(A[0].flatMap(x=>A[1].map(y=>Math.abs(x-y))));
    const T=cross(V),E=cross(F);
    const lc=Math.min(dist(B[0]+B[1]),dist(B[0]-B[1]));
    const capSets=B.map((z,k)=>{let A=[];const U=Math.max(z-m,K[k]*m-dist(z));
      for(let v=dist(z);v<=U;v++)if((v-z)%m===0||(v+z)%m===0)A.push(v);return A;});
    const Z=cross(capSets);
    const hot=A=>!A.has(0)&&!A.has(1);
    phase+=lc>1;cap+=hot(Z);total+=hot(T);exact+=T.size===1;fix+=hot(E);fixExact+=E.size===1;n++;
    if(!ex&&lc<=1&&hot(T)&&!hot(Z)&&j-i>=3)ex={W,g,s,K,b,actual,V};
   }
   i=j-1;
  }
  out.push({m,n,phase,cap,total,exact,fix,fixExact,ex});
 }
 return out;
}
console.log(JSON.stringify([brute(),replay(2000000)]));
```
