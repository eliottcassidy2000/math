# Five seams per 27 gaps: a sharper universal wheel bound

The [four-per-21 upper bound](https://github.com/eliottcassidy2000/math/blob/04227e841b0fc0919ec8662c0f4c7ba1c9a0bcc6/research/gilbreath-universal-repair-one-fifth-block-bound.md#the-eligible-word-condition-improves-the-ratio-to-421) improves to **5/27** asymptotically. Every eligible 28-letter residue word (no constant triple), from any nonzero entering residue mod 5, admits a split of its **27 gaps into five runs of length at most six**, with every new point nonzero mod 5. Exact replay also finds a failure at length 28 gaps for this particular five-run test: word 11212121221121221121211212121, entering point 2 mod 5, amplitude 1. Allowing fewer than five runs cannot help on this input: a run can always be subdivided while keeping the same legal distances, and 28 gaps with runs of size at most six require at least five anyway.

For n vertices write n−1=27q+r, 0≤r<27. Process the complete 27-gap blocks greedily, then the tail in runs of length at most four. The sufficient defect count is
```
5q + ceil(r/4) − 1.
```
The seams are chosen at prime 5 and fixed before treating larger primes. Starting from any nonzero point mod p≥7, each run has at most six new vertices. They exclude at most six initial half-gap residues, since the coefficients are 2,4,…,12 with none zero mod p. Thus the same seams work at every larger prime. At 3 use the prescribed word to fix every gap residue, and at 2 use odd points. CRT and the signed lifts at boundaries are exactly as in the earlier upper-bound construction: each larger difference accounts for at most one boundary. This works for common absolute residue c=1 or 2, since multiplying points and gaps by 2 scales the prime-5 check; swapping the mod-three letters negates the signs, and the check quantifies over all initial nonzero phases.

## Reproducible finite check

There are 514,229 eligible 28-letter words starting with 1. Precompute maps on sets of point phases for all length-≤6 bit patterns. A mask for the phase after a prefix remembers all possible arrivals; splittings that share that phase may be merged, not splittings that prescribe incompatible points. The failure branch below stops at the first witness, not the full count of length-29 failures.

```javascript
const F=Array.from({length:7},(_,l)=>Array.from({length:2**Math.max(0,l-1)},(_,b)=>Array.from({length:5},(_,x)=>{
 let R=0;
 for(let g=0;g<5;g++){
  let y=x,h=g;
  for(let j=0;j<l;j++){
   y=(y+2*h+20)%5;if(!y)break;
   if(j===l-1)R|=1<<y;else h+=(b>>j&1)?1:-1;
  }
 }
 return R;
})));
const R=F.map(z=>z.map(row=>Array.from({length:32},(_,mask)=>row.reduce((s,t,x)=>s|((mask>>x&1)?t:0),0))));
function check(L,K){
 let N=0,fail=null;
 function visit(i,last,last2,b,w){
  if(fail)return;
  if(i===L+1){
   N++;
   for(let x=1;x<5;x++){
    let D=new Uint8Array(L+1);D[0]=1<<x;
    for(let j=0;j<K;j++){
     const E=new Uint8Array(L+1);
     for(let t=Math.max(j,L-6*(K-j));t<=Math.min(6*j,L-K+j);t++)
      if(D[t])for(let l=Math.max(1,L-t-6*(K-j-1));l<=Math.min(6,L-t-(K-j-1));l++)
       E[t+l]|=R[l][b>>t&((1<<(l-1))-1)][D[t]];
     D=E;
    }
    if(!D[L]){fail=[w,x];break;}
   }
   return;
  }
  for(let a=1;a<=(i?2:1);a++){
   if(a===last&&a===last2)continue;
   const val=i>=2&&(a+last+last2)%3===2?1:0;
   visit(i+1,a,last,b+(i>=2?(val<<(i-2)):0),w+a);
  }
 }
 visit(0,0,0,0,"");return {N,fail};
}
const a=check(27,5),b=check(28,5);
if(a.N!==514229||a.fail||b.fail.join(",")!=="11212121221121221121211212121,2")throw Error("replay");
```

The word count follows the Fibonacci recurrence for runs of ones and twos. The three archived design moves are [a common cut before a Ferrers CRT split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md), [shared witnesses for crown budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md), and [named eligibility for residue guards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md). The unrestricted wheel bracket is now at least [1/9](https://github.com/eliottcassidy2000/math/blob/a3f517979e8b8cf884c4a7b1a0b62a2f5f4c9e81/research/gilbreath-first-two-defect-words-and-one-ninth-lower-bound.md) and at most 5/27. The construction does not enforce primes rather than admissible offsets, or bound actual prime gaps.
