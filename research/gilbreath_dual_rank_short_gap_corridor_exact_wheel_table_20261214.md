# Two short-gap rank tracks give a sharper prime-collar guard

[Neményi's terminal collar bound](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) uses only the genuine terminal track's short gaps. If the earlier aligned track is also short-gap, one can charge the entire rank displacement against the same periodic wheel obstruction. At small rank shifts this substantially shortens the possible collar. This is a guard against an altered history, not a bound on a wall height.

## Corridor rather than terminal track

Let p_i be the full prime sequence. Suppose
`p_(a+j+h)≡p_(a+j) mod M` for j=0,…,L−1, with h>0 and M even. Assume every gap in the complete true corridor from p_a through p_(a+h+L−1) is at most M. If L>h, the same assumption follows from capping both overlapping tracks. If L≤h one must explicitly check the gaps between the two tracks.

Writing g_i=p_(i+1)−p_i, the adjacent label locks give
`g_(a+j+h)≡g_(a+j) mod M` for j<L−1. The cap makes this equality of positive integers. Thus the **whole** h+L-label corridor is the beginning of an h-periodic gap word, whose period sum S is a nonzero multiple of M. Pick the least prime ell not dividing S and assume all corridor labels exceed ell. In each h-phase of the repeated word, exactly one block in every ell blocks hits zero mod ell. In h·ell cyclic positions there are h blocked positions, so the longest allowed run is at most h·(ell−1). Charging the entire corridor gives

    L ≤ h·(ell−2),

rather than h·(ell−1) for the terminal track alone. Wheel obstruction for the exact phase word is often stronger than this one-prime bound. This uses the [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) with an extra metric mark: a residue-period word becomes an actual integer-period word only under the shared cap.

## Exact finite wheel table for modulus and cap 8

Each period entry is in {2,4,6,8}. Enumerate the ordered h-period words having sum 0 modulo 8. For each, extend from offset 0 until the offsets cover every residue at some prime. With u labels, only primes ≤u can witness this obstruction. Parity is automatically safe, so test odd primes only. Since S≤8h and h≤10, ell≤7 and at most 60 allowed labels are possible; searching for the first failed addition checks a finite uniform bound. Assume corridor labels >61 so none can be equal to any prime at the witness threshold.

| Rank shift h | Max admissible corridor labels | Max possible collar labels (subtract h) | Number of attaining ordered period words | Largest actual collar through 10,000,000 |
|---:|---:|---:|---:|---:|
| 1 | 2 | 1 | 1 | 1 |
| 2 | 4 | 2 | 1 | 2 |
| 3 | 6 | 3 | 1 | 3 |
| 4 | 11 | 7 | 2 | 5 |
| 5 | 11 | 6 | 2 | 3 |
| 6 | 11 | 5 | 2 | 4 |
| 7 | 10 | 3 | 2 | 2 |
| 8 | 12 | 4 | 10 | 2 |
| 9 | 14 | 5 | 4 | 2 |
| 10 | 15 | 5 | 2 | 2 |

The first three wheel bounds are attained unconditionally by actual consecutive-prime corridors: (89,97); (263,269,271,277); and (151,157,163,167,173,179). In the third, period gaps 6,6,4 sum to 16, so the two three-label tracks agree even modulo 16. At h=4, the 11-label admissible word can start with period (4,6,8,6); one cannot identify this wheel optimum with the largest prime occurrence found by the finite scan.

**Conditional attainability of the wheel table.** Under the affine prime-tuples conjecture, any finite admissible offset pattern counted here occurs as consecutive primes. For each undesired integer offset inside its span, reserve a different auxiliary prime larger than the span, and impose by CRT a starting residue that makes that position composite. Each desired offset remains coprime to the auxiliary modulus, because it differs from the corresponding undesired offset by a nonzero amount less than the prime. At every other prime the affine family retains the original admissibility. The conjecture would then realize all desired labels as primes at arbitrarily large starts, with the intervening offsets composite. This only realizes the *local corridor*: it says nothing about whether an altered history containing it preserves a whole earlier Gilbreath chart.

## Replay

~~~js

const ps=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97];
function wheel(h,M){
 const g=Array(h).fill(0),out={h,best:0,count:0,first:null};
 function inspect(S){
  const hi=h*(ps.find(p=>S%p)-1);
  const plist=ps.filter(p=>p<=hi+1), masks=Array(plist.length).fill(1n),offset=[0];
  for(let n=1;n<=hi;n++){
   offset.push(offset[n-1]+g[(n-1)%h]);
   for(let j=0;j<plist.length&&plist[j]<=n+1;j++){
    const p=plist[j];
    if(p===n+1)for(let k=1;k<n;k++)masks[j]|=1n<<BigInt(offset[k]%p);
    masks[j]|=1n<<BigInt(offset[n]%p);
    if(masks[j]===(1n<<BigInt(p))-1n)return n;
   }
  }
  throw Error("missing wheel obstruction");
 }
 function go(i,s){
   if(i===h){if(s%M)return;const n=inspect(s);
    if(n>out.best){out.best=n;out.count=0;out.first=g.slice();}
    if(n===out.best)out.count++;return;}
   for(let z=2;z<=M;z+=2){g[i]=z;go(i+1,s+z);}
 }
 go(0,0);return out;
}
function scan(limit,M,hMax){
 const c=new Uint8Array(limit+1),P=[];
 for(let x=2;x<=limit;x++)if(!c[x]){P.push(x);for(let j=x*x;j<=limit;j+=x)c[j]=1;}
 const out=[];
 for(let h=1;h<=hMax;h++){
  let r=0,max=0,where=0,bad=0;
  for(let j=1;j<P.length;j++){
   if(P[j]-P[j-1]>M)bad=j;
   if(j<h||P[j-h]<=61||(P[j]-P[j-h])%M){r=0;continue;}
   r++;
   const L=Math.min(r,j-h-bad+1);
   if(L>max){max=L;where=j;}
  }
  out.push([h,max,max?P.slice(where-max-h+1,where+1):[]]);
 }
 return out;
}
const C=Array.from({length:10},(_,i)=>wheel(i+1,8));
if(C.map(x=>x.best).join()!=="2,4,6,11,11,11,10,12,14,15"||
   C.map(x=>x.count).join()!=="1,1,1,2,2,2,2,10,4,2")throw Error("wheel table");
const A=scan(10000000,8,10);
if(A.map(x=>x[1]).join()!=="1,2,3,5,3,4,2,2,2,2")throw Error("actual scan");
console.log({C,A});
~~~

The current six-successor skipped-history wall witness is not excluded by a small-shift guard. For a proof of Gilbreath the real consecutive history is untouched (h=0), and the remaining issue is still a sound bound on the actual next-gap basin or another integer wall invariant.
