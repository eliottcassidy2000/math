# A nonneutral seventh gap lowers the universal wheel bound to 6/35

The [six-gap whole-tape bound](https://github.com/eliottcassidy2000/math/blob/4de22e2f2321097f0221a0422760f81a5eed9426/research/gilbreath-six-gap-shared-seams-sharp-four-per-twenty-three.md) is 4/23. Allowing [neutral seventh gaps](https://github.com/eliottcassidy2000/math/blob/d329600cc558a276df5566413616fe20e57163a8/research/gilbreath-neutral-seventh-gap-repair-nine-per-fifty-two.md) improved it to 9/52. Here is a different way to admit a **nonneutral** seventh gap: require the immediately preceding run to have at most five gaps. The following rule works for every eligible residue word and either common absolute-difference residue:

* At most 30 clean runs suffice for each 175-gap chunk, from every entering nonzero phase modulo 5, with no seven-gap run first.
* A run has at most seven gaps and any seven-gap run is preceded inside the chunk by a run of length at most five.
* Keep the seams selected at 5. Without carrying a mod-7 phase in the state, the same seams still lift at 7 and at all larger primes.

This bounds the universal number of larger differences by (6/35)(n−1)+O(1) for n vertices, by greedy 175-gap chunks and a tail of runs of length at most four. It improves 9/52 slightly and does not claim optimality for the seven-gap rule or the unrestricted problem.

## The two-phase reserve at 7

Let h denote the first doubled half-gap of the upcoming run, and x its entering point. Its j-th new point is x+jh+C_j, for a marked correction C_j. At p=7, if the run has length seven, its last point equals x+C_7 and so forbids exactly one entering point. For any allowed x the first six points each forbid just one h, so a valid h exists. If the previous run has length L≤5, from **any** nonzero point it admits at least 7−L≥2 choices of h. Since multiplication by L is invertible mod 7, these lead to at least two distinct exit points. Choose one avoiding the single forbidden entrance for the seven-gap run. Pair these runs greedily; pairs cannot overlap because a seven-gap run cannot be a predecessor of length ≤5. Standalone runs of length ≤6 extend from every nonzero point as usual. At any p≥11, a run of length ≤7 automatically admits a first gap, even without its predecessor. CRT combines the phase choices *after* the common seams are fixed. Actual differences can have their required signs and positivity after the same unconstrained lifts as in the previous bounds.

## Exact finite-state replay modulo 5

At each prefix and each of four residues retain the minimum number of runs. Keep a second minimum for paths whose final run had at most five gaps. Take length-seven transitions only from that second minimum. Lengths 1 through 6 come from the first; length ≤5 updates both. The empty prefix does not count as a short predecessor. The last seven distance rows, six signs, and two letters form an exact normalized state. Normalization subtracts the current unconstrained row minimum. Histories with identical normalized state have the same future increments; keeping the **larger** absolute cost is correct when taking the worst case across words. The source code returns 30 and 18,614 states at length 175.

```javascript
const U=127;
const tr=Array.from({length:8},(_,L)=>Array.from({length:1<<Math.max(0,L-1)},(_,m)=>Array.from({length:4},(_,x)=>{
 let A=0;
 for(let g=0;g<5;g++){let y=x+1,v=g;
  for(let j=0;j<L;j++){y=(y+v+20)%5;if(!y)break;
   if(j===L-1)A|=1<<(y-1);else v+=(m>>(L-2-j)&1)?2:-2;
  }
 }
 return [0,1,2,3].filter(i=>(A>>i)&1);
})));
function key(a,b,m,row){return String.fromCharCode(a,b,m,...row.map(v=>v+128))}
let S=new Map();
for(let a=1;a<=2;a++)for(let b=1;b<=2;b++)for(let x=0;x<4;x++){
 const row=[U,U,U,U];row[x]=0;
 S.set(key(a,b,0,[...row,U,U,U,U,1,1,1,1,1,1,1,1]),0);
}
for(let N=1;N<175;N++){
 const T=new Map();
 for(const [s,old] of S){
  const a=s.charCodeAt(0),b=s.charCodeAt(1),m=s.charCodeAt(2),row=Array.from(s.slice(3),v=>v.charCodeAt(0)-128);
  for(const d of [-2,2]){
   const c=(2*b-a+d+9)%3;if(!c)continue;
   const mm=((m<<1)|(d>0))&63,dst=Array(8).fill(U);
   for(let L=1;L<=Math.min(7,N+1);L++){
    const t=tr[L][mm&((1<<(L-1))-1)];
    for(let x=0;x<4;x++){
     const z=row[row.length-8*L+x+(L===7?4:0)];if(z===U)continue;
     for(const y of t[x]){if(z+1<dst[y])dst[y]=z+1;if(L<=5&&z+1<dst[y+4])dst[y+4]=z+1;}
    }
   }
   const u=Math.min(...dst.slice(0,4)),rr=row.concat(dst).slice(-56).map(v=>v===U?U:v-u);
   const k=key(b,c,mm,rr);
   if((T.get(k)??-1e9)<old+u)T.set(k,old+u);
  }
 }
 S=T;
}
if(S.size!==18614||Math.max(...S.values())!==30)throw Error("replay");
```

All code costs are small: the unconstrained row always admits length-one continuation, and a short-last path can be obtained at each endpoint by a length-one final run, so 127 is safely outside the finite range of normalized rows. Indeed any final length-one run can reach any nonzero endpoint mod 5, and a shortest solution for N−1 gaps can be concatenated with it. At most seven more runs connect any earlier retained row to the newest; normalization therefore keeps all finite deviations far below the sentinel.

Archive moves: [the marked arrival budget in crown banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crown-shared-high-low-shadow-budget.md) suggests keeping two possible exits to survive one subsequent exclusion; [Ferrers residue splitting](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) dictates cutting first and gluing actual phases second; the [named rail list warning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) is why a count of preceding runs is insufficient without retaining the recent run type. This is a wheel bound only, not a theorem about consecutive primes.
