# The signed erasure frontier at 19, 20 and 21 Brier guards

Use the [fixed marked period-240 family](https://github.com/eliottcassidy2000/math/blob/38fa2ed7d7ba18f46363f742c69eea85ea4b6b20/research/brier240-fixed-template-global-nineteen-guard-optimum.md). Hold phases of any retained old guard fixed, allow any subset of the six allowed new primes and any minus phase for each. Its plus phase is displaced by half its order. First require full cover on both signs. Define S to count signed cells with at least two guards; define J to count phases with at least two guards on **each** sign. These are guarantees independent of which guard is erased. S is not 480 minus the worst number of cells lost in a *common* erasure; see the distinct [worst-common-erasure frontier](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-brier240-fixed-template-erasure-pareto.md).

| guards | distinct full-cover panels | nondominated (S,J) | multiplicity of the listed scores |
|---:|---:|---|---|
| 19 | 24 | (198,26) | 16 |
| 20 | 4480 | (203,31) | 16 |
| 21 | 4504 | (208,28), (206,30), (205,31), (204,32) | 48,160,1312,2360 |

The twentieth guard buys a joint gain of five, from 26 to 31. The last joint phase costs the twenty-first guard. With all 21 guards, buying the last four joint phases from the largest S point costs four total signed cells. The 20-guard optimum is dominated in unconstrained (S,J) by a 21-guard assignment, but also has the exact separate interpretation “keep 61681 in the same 16 optimal 19-guard repairs,” in agreement with the [six-mask classification](https://github.com/eliottcassidy2000/math/blob/e0a10ce1130c9465932f418ef9196890e2e20a0a/research/euler-brier240-joint-erasure-six-masks.md).

A capacity check explains why this is a partial protection question: before adding anything, the old guard loads have histogram {0:12, 1:280, 2:136, 3:22, 4:26, 5:2, 6:2}. They need 304 further signed incidences to reach a double cover, but all six additions together supply only 60. The location and cross-sign overlap of the new incidences, not only their count, determine the displayed frontier.

## Exact replay (Node or V8)

The fixed old-hole search branches on a hole with the fewest remaining guard/phase options. Every all-six full assignment is found, because whenever old plus a partial assignment covers all holes, there is at most one unassigned new guard (at least five are needed, as in the linked proof; also asserted below). Deletion tests all sub-banks with at most two deletions. A guard can be removed only if it has no exclusive cell. Two such guards can be removed together iff their common cells have multiplicity at least three. Duplicate assignments after deletion are canonically keyed by retained rows.

```js
const A=[[3,2,0,1],[7,3,null,1],[5,4,1,3],[31,5,null,2],[17,8,3,7],[11,10,5,0],[13,12,8,2],[151,15,null,9],[41,20,18,8],[241,24,7,19],[331,30,21,6],[61681,40,7,27],[61,60,26,56],[1321,60,14,44],[4562284561,120,78,18]], B=[[257,16],[97,48],[673,48],[4278255361,80],[394783681,240],[46908728641,240]];
const N=240, all=(1n<<480n)-1n, low=(1n<<240n)-1n;
const pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n;};
function mask(d,r,s){let z=0n;for(let e=0;e<N;e++){
 if(r!==null&&e%d===r)z|=1n<<BigInt(e);
 if(s!==null&&e%d===s)z|=1n<<BigInt(N+e);
}return z;}
let old=A.map(([p,d,r,s])=>mask(d,r,s));
let bank=B.map(([p,d])=>Array.from({length:d},(_,r)=>mask(d,r,(r+d/2)%d)));
let H=all^old.reduce((a,b)=>a|b,0n), opt=[];
for(let m=H;m;m&=m-1n){let bit=m&-m;
 opt.push(bank.flatMap((v,i)=>v.flatMap((x,r)=>x&bit?[[i,r]]:[])));
}
let R=B.map(()=>-1), seen=new Set(), built=new Set();
let out={19:new Map(),20:new Map(),21:new Map()};
function put(){
 let key=R.join();if(built.has(key))return;built.add(key);
 let row=[...old,...bank.map((v,i)=>v[R[i]])],u=0n,v=0n,w=0n;
 for(let x of row){w|=v&x;v|=u&x;u|=x;}
 if(u!==all)throw Error("coverage");
 function keep(prot,...omit){
   let k=R.map((r,i)=>omit.includes(15+i)?-1:r).join()+":"+omit.filter(i=>i<15).join();
   out[21-omit.length].set(k,[pop(prot),pop(prot&(prot>>240n)&low)]);
 }
 keep(v);
 let O=row.map((x,i)=>x&~v?-1:i).filter(i=>i>=0);
 for(let i of O){keep(v&~(row[i]&~w),i);
   for(let j of O)if(j>i&&!(row[i]&row[j]&~w)){
      let once=0n,twice=0n;
      for(let t=0;t<row.length;t++)if(t!==i&&t!==j){twice|=once&row[t];once|=row[t];}
      if(once!==all)throw Error("pair");
      keep(twice,i,j);
   }
 }
}
function search(h){
 let key=R.join();if(seen.has(key))return;seen.add(key);
 if(!h){let i=R.indexOf(-1);if(i<0)return put();if(R.indexOf(-1,i+1)>=0)throw Error("five");
  for(let r=0;r<bank[i].length;r++){R[i]=r;put();}R[i]=-1;return;}
 let hit=null;
 for(let m=H,j=0;m;m&=m-1n,j++)if(h&(m&-m)){
  let q=opt[j].filter(([i,r])=>R[i]===-1);if(!q.length)return;
  if(!hit||q.length<hit.length)hit=q;
 }
 for(let [i,r] of hit){R[i]=r;search(h&~bank[i][r]);R[i]=-1;}
}
search(H);
for(let n of [19,20,21]){
 let T=out[n],counts={};for(let z of T.values())counts[z]=(counts[z]??0)+1;
 let U=Object.keys(counts).map(z=>z.split(",").map(Number));
 let F=U.filter(([a,b])=>!U.some(([c,d])=>c>=a&&d>=b&&(c>a||d>b))).sort((a,b)=>b[0]-a[0]);
 console.log(n,T.size,F.map(z=>[...z,counts[z]]));
}
```

## Transfer back to the row-174 coarse tape

The shared certificate language is **two marks per failed candidate**. For a cover, the marks are distinct guard primes at a signed phase. For [finite Gilbreath erasure](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md), the marks are distinct prime rejectors of an alternative integer tape. In the former setting the row labels are static; in the latter the bad tapes have to be derived by the nonlinear fold.

A bounded follow-up on the actual prime collar gave a useful negative. Around zero-based gap 5,417,984 (the 90 half-gap after 93,685,439), test balanced flips +2 and −2 at two indices separated by at most 12, with first index in [5,417,804,5,418,214], preserving its two-choice raw band. In the pool keep only moves whose displaced-composite factors hit at most one prime in the union of the original 12 and the two linked rejection clauses. This gives 130 candidates. For a pair require disjoint footprints, gap between footprints at most 174, each move individually cold at row 174, and combined factor intersection with the old union still at most one. All 3040 pairs remain cold. That is a local negative on disjoint pairs, not a general impossibility: a further new clause needs a wider search, overlapping edits, or higher arity in this collar.
