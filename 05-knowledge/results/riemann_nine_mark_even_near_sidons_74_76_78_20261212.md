# Below the 80-clock: exact nine-mark near-Sidon costs at 74, 76 and 78

[Euler's orbit syndrome](https://github.com/eliottcassidy2000/math/commit/752b786dbcc5f421fd4aa7dcbfd75cd79995192a) and [Kaczynski's cut-code calculation](https://github.com/eliottcassidy2000/math/commit/e73dd1e3980f5c1e6c0b34fc218598bcebded184) give a sharp two-error result for signings of the 37-point biplane block. The unrestricted nine-mark near-clock problem has the same best defect at 74, but **two** affine geometries: one is a biplane lift and the other is not. The 76- and 78-clocks have different physical repair costs despite still lying below the [exact Sidon threshold of 80](https://github.com/eliottcassidy2000/math/commit/a60cc63d3aa162946552b2eeb1876fbd1ececbed).

We count unsigned difference defect and then translate it to the number of four-cycles in the actual cyclic bipartite contact graph. These are circulant contact counts, not claims about arbitrary girth-six or arbitrary [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19) charts.

| Even clock M | Least defect | Normalized completions at that defect | Affine classes | Least contact four-cycles | Classes attaining that count | Chart-programmable classes among the minimizers |
|---:|---:|---:|---:|---:|---:|---:|
| 74 | 2 | 72 | 2 | 148 | 2 | 2 |
| 76 | 2 | 544 | 16 | 114 | 2 | 2 |
| 78 | 1 | 82 | 4 | 78 | 4 | 2 |

## 1. The defect search is global, not fixed-support

For nine distinct marks D⊂Z/M, let a be the number of unordered antipodal pairs. For 1≤j<M/2 let m_j count the number of unordered pairs of circular distance j. Define the defect

    E = a + Σ_(j<M/2) max(m_j−1,0).

Thus E counts the number of the 36 unordered pairs not contributing a new nonantipodal circular distance. This is relative to a Sidon target; it is not simply the number of unused slots when M>74.

Every candidate with E≤2 has at least 2(36−E)≥68 distinct nonzero directed nonantipodal differences (both signs of each live distance). At M=74,76,78 the number of nonzero nonunits is respectively 37,39,53, so some difference is a unit. Affinely normalize that ordered pair to 0,1. The exact search now grows every increasing extension of {0,1}. When adding a mark, it rejects as soon as a third defect is incurred (a second at 78). Earlier pairs persist, so the defect cannot subsequently decrease. The only other pruning is leaving enough sites for the remaining marks. Hence no form of quotient support or mark symmetry was assumed. The absence of zero defects at 78, and of either zero or one at 74 and 76, is part of the replay.

Affine grouping takes the lexicographically least sorted list after multiplying by any unit and translating any one mark to zero. At 74 the two representatives are:

* `0,1,2,4,17,42,47,56,68`: double distances 1 and 2, missing 11 and 24; deleting 0 or 2 repairs both. The projection mod 37 is **not** a biplane (for example, quotient unsigned distance 2 occurs three times).
* `0,1,3,7,25,35,54,61,66`: double distances 7 and 20, missing 17 and 30; deleting any of 0, 7, 54, 61 repairs both. The projection mod 37 **is** a biplane. This is the orbit of the two-defect parity lifts used in Euler's 74→80 repair.

Both classes have 36 normalized completions and no antipodes. Their 3+6 parity split gives exactly 36 ordered unit differences per board, so the affine stabilizers are trivial and the two classes contain 5,328 unnormalized mark sets in total.

## 2. Why the physical cost is 148, 114, 78

The number of common blue neighbors of two red hubs at directed displacement j is the ordered difference multiplicity of j. Choosing two of their common neighbors defines one four-cycle. Count ordered red pairs and divide by two. The resulting formula is

    C4/M = Σ_(j<M/2) binom(m_j,2) + (1/2) binom(2a,2).

Thus an antipodal pair is not equivalent to an ordinary repeated distance: when isolated it is half as expensive in this count. In general C4/M≥E−1/2, since binom(m,2)≥m−1 for m≥1 and binom(2a,2)/2≥a−1/2. Therefore no candidate above the least defect can beat the displayed minima.

The 16 classes at 76 split into fourteen with two ordinary duplicated distances and two with one duplicated distance and one antipodal pair. The latter two have C4=114; their representatives are `0,1,3,9,13,20,34,39,61` and `0,1,3,15,23,28,32,39,58`. In both, the antipodal pair is {1,39} and the ordinary duplicated distance is 19. At 78 all four classes have one repeated distance and no antipode.

For a self-reflecting programmed circulant chart with nine rails, the shifts must be put in the sum class ΣD≡−1 mod M. At 74 and 76 a translation suffices since gcd(9,M)=1. At 78 this is possible for an affine orbit iff its mark sum is nonzero mod 3 (use negation first if necessary). Of its four minimizers, two pass: representatives `0,1,2,7,37,47,51,59,62` and `0,1,3,7,15,31,36,59,68`. Thus 78 is physically attained as the cycle count in the programmed model too. Every attained circulant contact graph is connected because its shift differences include a unit.

## Archive inputs and replay

* [Integer Sidon patch collisions](https://github.com/eliottcassidy2000/math/blob/0588a49fe5b049a48361814ddcdc01bce6a2ca8e/05-knowledge/results/shannon_sid44_integer_patch_parabolic_collision_profile_20261211.md) suggested counting defect increments at each added mark.
* [Level-11 signed isogeny fibers](https://github.com/eliottcassidy2000/math/blob/8db508f447db2f66df087eab97ef29a332ee0f79/05-knowledge/results/weil_level11_isogeny_signed_cycle_fibres_20261211.md) suggested separating the exact biplane-fiber readout from the numerical cost.
* [Pythagorean reversal cancellation](https://github.com/eliottcassidy2000/math/blob/98a9a1e7e460a25e8cd627c0f109f1022c245e43/05-knowledge/results/pythagorean_apex_and_slot_cancellation_20261208/README.md) suggested treating the self-reversing displacement separately rather than folding it like the other signs. These analogies do not identify this finite clock with any Frobenius chart.

The deterministic replay visits about nine million eligible partial normalized boards across the three clocks. It prints the profiles and every cycle-minimizing affine representative.

```js
function scan(N,budget,k=9){
 const H=N>>1,stat=Array(k+1).fill(0),X=[0,1];
 let best=[],num=0;const hist=Array(budget+1).fill(0);
 function go(a,lo,hi,loss){
  stat[X.length]++;
  if(X.length===k){hist[loss]++;num++;if(true)best.push(X.slice());return;}
  const have=k-X.length;
  for(let v=a;v<=N-have;v++){
   let l=lo,h=hi,t=loss;
   for(let i=0;i<X.length;i++){
    let d=v-X[i];if(d>H)d=N-d;
    if(d===H){t++;}
    else if(d<32){const b=1<<d;if(l&b)t++;else l|=b;}
    else {const b=1<<(d-32);if(h&b)t++;else h|=b;}
    if(t>budget)break;
   }
   if(t<=budget){X.push(v);go(v+1,l,h,t);X.pop();}
  }
 }
 go(2,2,0,0);
 return {N,budget,num,stat,best,hist};
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function classify({N,best}){
 const H=N/2,canon=new Map(),profiles=new Map();let min=Infinity,numMin=0;
 for(const D of best){
  let key;
  for(let a=1;a<N;a++)if(gcd(a,N)===1)for(const z of D){
   const s=D.map(x=>(a*(x-z)+N*N)%N).sort((x,y)=>x-y).map(x=>String(x).padStart(2,"0")).join(" ");
   if(key===undefined||s<key)key=s;
  }
  if(canon.has(key)){canon.get(key).count++;continue;}
  const A=key.split(" ").map(Number);
  function count(D){
   const c=Array(H+1).fill(0),R=Array.from({length:H+1},()=>[]);
   for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){let r=D[j]-D[i];r=Math.min(r,N-r);c[r]++;R[r].push([D[i],D[j]]);}return [c,R];
  }
  const [c,R]=count(A);
  const four=N*c[H]*(2*c[H]-1)/2+N*c.slice(1,H).reduce((s,x)=>s+x*(x-1)/2,0);
  const repair=A.filter(y=>{const [z]=count(A.filter(x=>x!==y));return !z[H]&&z.slice(1,H).every(x=>x<2);});
  const pattern=[c[H],c.slice(1,H).filter(x=>x>1).sort().join("+"),repair.length].join(":");
  profiles.set(pattern,(profiles.get(pattern)||0)+1);
  canon.set(key,{count:1,four,repair,B:c.map((v,i)=>v>1&&i<H?[i,v]:null).filter(Boolean),ant:c[H],miss:c.slice(1,H).map((v,i)=>!v?i+1:0).filter(Boolean)});
 }
 for(const y of canon.values()){if(y.four<min){min=y.four;numMin=0;}if(y.four===min)numMin++;}
 return {N,orbits:canon.size,c4:min,numMin,profiles:[...profiles].sort(),classes:[...canon].sort()};
}
for(const [N,k,num,orbs,c4] of [[74,2,72,2,148],[76,2,544,16,114],[78,1,82,4,78]]){
 const a=scan(N,k),B=classify(a);
 if(a.num!==num||a.hist.some((x,i)=>i<k&&x)||B.orbits!==orbs||B.c4!==c4)throw Error(N);
 const min=B.classes.filter(([,x])=>x.four===c4);
 const program=min.filter(([key])=>{
  const sum=key.split(" ").reduce((s,x)=>s+Number(x),0);
  return gcd(sum,gcd(9,N))===1;
 });
 if(program.length!==2)throw Error("programmability");
 console.log(N,a.stat,B.profiles,min,program.length);
}
```
