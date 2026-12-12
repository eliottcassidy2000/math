# Physical two-lane alignment cuts the flat-row-84 ceiling to depth 707

No cap-18 word in the 73# residue model with 128-periodic selected-site parity can have **710 selected sites**. In the late height-six branch, flat row 84 forces the requisite periodicity, so its possible depths are now **168–707**, improving [Cauchy's 727 bound](https://github.com/eliottcassidy2000/math/commit/6d3330d1d4e3df3ee4c8f6f72a04b146cbd182e3). This is an exclusion from the residue model, not a witness at depth 707 or a proof of Gilbreath's conjecture.

## Put the physical gap into the lane comparison

Ordinary longest common subsequence compares the parity labels in two lane windows but permits an arbitrarily large physical jump. Use a directed acyclic graph of pairs (i,j) with matching parity labels on sorted site lists x,y. A paired move from (i',j') to (i,j) is legal exactly when i'<i, j'<j and both x_i−x_i' and y_j−y_j' are at most 18. The optimum is a longest path in this paired board. Its recurrence is

    D(i,j) = 1 + max D(i',j') over the predecessor rectangle,

on matching parity, with empty maximum zero and D=0 at a mismatch. The rectangle's left edges are the earliest indices within physical distance 18. Compute one horizontal sliding maximum per row with a monotone queue, then take the maximum over the allowable preceding rows. There are at most nine preceding raw sites within distance 18 on an odd wheel, so the work is linear in the size of the two-lane board for this fixed cap. This is an exact paired filter, not an assumption that the surviving pairwise choices can all be joined.

The distinction from ordinary LCS is real even in a toy control. On x=(1,11,21) and y=(1,17), parity labels are (0,1,0) and (0,0). Their ordinary LCS has length two; the only matching length-two word requires the forbidden jump 1→21 on x.

## Why it is safe before finishing the wheel

With n desired sites and E extra sites in a raw component, the selected index of rank k lies between k and k+E. Thus in lane i the selected word occurs in the raw window starting at 128i and extending by its lane length plus E. A real periodic choice has the same parity prefix in any two lanes, of length the shorter lane. Both of its chains obey the physical gap bound. Consequently if one paired window fails, no selected word exists in this whole component. Later wheel lifts only delete sites, split the remaining components, and allow translation and reflection of the relative shape. None can turn a rejected parent into a feasible descendant. The test can therefore be used immediately at prime 67, before expanding primes 71 and 73. It is run again on final candidates before the full phase-prefix/suffix search. Simultaneously complementing the two parity strings changes no comparison.

## Exact counts at the 710-site threshold

| Step | Count |
|---|---:|
| Reflected relative components just after the prime-67 lift, before the new screen | 576,721 |
| Prime-67 components after ordinary and physical pair tests | 30,536 |
| Descendant components at 73#, after deduplication | 565,362 |
| Final components rejected by physical pairs after passing ordinary pair LCS | 233,394 |
| Final phase-search initial cases | 62,459 |
| Phase search nodes | 687,199,551 |
| Physical calls | 343,262,886 |
| Branches rejected by physical calls | 320,322,808 |
| Survivors / stopped guards | 0 / 0 |
| Maximum assigned phase bits | 48 |

The 67 filter combines the ordinary parity screen and the new linked filter, so the full reduction there is not attributed to the linked filter alone. The final 233,394 counter separately isolates the additional physical-pair exclusions. Every final board closed without a stop. As in the preceding flat-row proof, a longer admissible selected word would contain one of this length. Small-start issues are covered by the ancestry result cited by Cauchy.

Compile [the native replay](nemenyi_gilbreath_gap_linked_pair_prefilter_20261212.cpp) with C++20 and OpenMP, then run it with arguments `710 4 73`. The interval transfer and full phase search descend from Cauchy's native replay; the paired recurrence and its use at a partial wheel are new. The following independent small control checks the linked recurrence against exhaustive subset enumeration and reports 3,782 strict improvements on ordinary LCS in 10,000 examples.

```js

function brute(x,a,y,b,G){
 const pool=(z,w)=>{const S=new Set;for(let m=1;m<1<<z.length;m++){let p=-1,s="";for(let i=0;i<z.length;i++)if(m>>i&1){if(p>=0&&z[i]-z[p]>G){s="";break;}p=i;s+=w[i];}if(s)S.add(s);}return S;};
 const A=pool(x,a),B=pool(y,b);return Math.max(0,...[...A].filter(z=>B.has(z)).map(z=>z.length));
}
function fast(x,a,y,b,G){
 const H=Array.from(x,()=>Array(y.length).fill(0));let best=0,low=0;
 for(let i=0;i<x.length;i++){
  while(x[i]-x[low]>G)low++;
  const Q=[],V=[];let h=0,t=0,j0=0;
  for(let j=0;j<y.length;j++){
   let m=0;
   if(a[i]===b[j]){for(let k=low;k<i;k++)m=Math.max(m,H[k][j]);m++;best=Math.max(best,m);}
   while(h<t&&V[t-1]<=m)t--;
   Q[t]=j;V[t++]=m;
   if(j+1<y.length){
    while(y[j+1]-y[j0]>G)j0++;
    while(h<t&&Q[h]<j0)h++;
    H[i][j+1]=h<t?V[h]:0;
   }
  }
 }
 return best;
}
let s=0xDECADE23;const rnd=n=>{s^=s<<13;s^=s>>>17;s^=s<<5;return (s>>>0)%n;};
let tested=0,strict=0;
for(let k=0;k<10000;k++){
 const gen=()=>{let x=0;const z=[],w=[];for(let m=1+rnd(9);m--;){x+=1+rnd(6);z.push(x);w.push(rnd(2));}return [z,w];};
 const X=[...gen(),...gen()],G=1+rnd(10),A=brute(...X,G),B=fast(...X,G);
 if(A!==B)throw Error(JSON.stringify([X,G,A,B]));
 strict+=B<brute(...X,1000);tested++;
}
console.log({tested,strict});

```
