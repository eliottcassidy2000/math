# The 84-clock's best near-Sidon board loses its advantage when programmed

[Hadamard's abelian census](https://github.com/eliottcassidy2000/math/commit/4313ce12a04f829194e38ba4f8ba5ced746b4852) rules out a perfect nine-mark Sidon board at 82 and 84. Below the perfect order 80, [the cyclic near-Sidon counts](https://github.com/eliottcassidy2000/math/commit/242fe955b76adb44571a31e7e7b7471b724bbc09) distinguish ordinary repeats from antipodal pairs. Here is the continuation for these abelian clocks:

| Address group | Minimum four-cycles on its nine-shift contact graphs | Affine classes attaining this minimum | Minimum for standard programmed cyclic reflection rails |
|---|---:|---:|---:|
| C_19 × C₂² (order 76) | 114 | 1 | not asserted |
| C_82 | 82 | 14 | 82 |
| C_84 | 42 | 3 | **84** |
| C_21 × C₂² (order 84) | 84 | 8 | not asserted |

The noncyclic 76 minimum ties the earlier cyclic 76 minimum, but its three bad pairs have *three different involution colors*, not the cyclic combination of one involution and one repeated ordinary difference. At 84 the unprogrammed cyclic gain of 42 cycles is lost completely once the shift-sum condition is enforced. This is a statement about these contact models, not unrestricted [Erdős #19](https://conjectures.io/problems/erdos19-erdos-19).

## Exact weighted defect on an even abelian group

For each noninvolutory inverse pair {g,−g}, count the number m_g of unordered mark pairs with that difference up to sign. For each nonzero involution h count the number a_h of unordered mark pairs with difference h. The count of four-cycles satisfies

    2 C4/|G| = Σ_(inverse pairs) m_g(m_g−1)
              + Σ_(involutions) a_h(2a_h−1).

Indeed directed shifts g and −g each have multiplicity m_g, whereas at h a pair contributes both orientations to the same shift, giving 2a_h. Count pairs of common blue neighbors, then divide the red-pair count by two. When adding a mark, a new difference pair of the first kind adds 2m_g to the displayed integer score, or 4a_h+1 for an involution. This permits exact monotone pruning.

If the score is ≤3, at least 33 of the 36 unordered pairs yield distinct noninvolutory inverse classes: the score dominates the number of involution pairs plus ordinary repeat excess. Thus at least 66 distinct noninvolutory directed differences are present.
For C_82 and C_84 that exceeds the respective nonzero nonunit counts 41 and 59, so some ordered pair normalizes to {0,1}. For C_m×C₂² (m=19,21) there are 3φ(m) good differences with unit first entry and nonzero second entry. There are only respectively 21 and 47 other nonzero differences, so one of the good differences normalizes to ((0,0),(1,1)). Automorphisms independently multiply the first coordinate by a unit and permute the three nonzero second entries. All counts below are exhaustive in these normalizations and the objective is invariant under affine changes. The low-score graphs are connected: their differences cannot lie in a proper subgroup of size at most |G|/2.

## What the optima look like

* **Noncyclic 76.** No normalized completion has score below 3; the 32 completions at score 3 comprise one affine orbit. Using integer encoding 4a+b for (a,b), its representative is `0,1,2,4,16,25,30,38,45`. Each of the three nonzero involutions appears once; every other used inverse class appears once.
* **Cyclic 82.** The 520 completions at defect one all have one repeated distance and no antipode; there are 14 affine orbits. One representative is `0,1,2,6,13,16,38,55,64`. There is no perfect completion. A board of unsigned defect≥2 has score≥3 here, since the ambient cyclic group has only one nonzero involution. All affine classes are programmable after translation because gcd(9,82)=1.
* **Cyclic 84.** The 1,136 completions at defect one are 53 affine classes. The 62 antipodal-only completions form three classes, represented by `0,1,3,7,22,45,50,58,75`, `0,1,3,9,16,21,35,45,62` and `0,1,3,16,20,45,51,63,77`. Their mark sums are all zero mod 3, an affine-invariant divisibility condition since 9 is divisible by 3. None can be moved to ΣD≡−1 mod 84 as the standard programmed rails require. Of the remaining 50 classes, 23 have a nonzero sum mod 3 and therefore can be programmed (negate if necessary, then translate). Each has one ordinary repeat and four-cycle count 84. For instance use the affine class of `0,1,2,6,14,29,47,54,64`.
* **Noncyclic 84.** There are no completions of score 0 or 1. The 516 at score 2 group into eight affine classes. Six use two different involutions once each, with no ordinary repeat; two use a single ordinary repeat and no involution. That is a tie in the weighted count with two genuinely different difference profiles.

## Replay and archive inputs

The replay prints the terminal classes in the low-score ranges and verifies all counts. The cyclic scan uses monotone defect≤1, which includes all candidates of score≤2 in a cyclic group (defect≥2 forces score≥3). The noncyclic scan directly uses the exact score. Both scans can take tens of seconds in ordinary JavaScript.

* [First Vandermonde resonance](https://github.com/eliottcassidy2000/math/blob/7a65d435564b042488250c89439e1045b3c5450c/05-knowledge/results/kaczynski_erdos885_first_resonance_vandermonde_price_20261211.md) suggested normalizing only after proving a unit difference exists.
* [Signed-runner coset collision](https://github.com/eliottcassidy2000/math/commit/de02adb08a2b96573ec479cf9e90053946ee2421) suggested tracking involutions separately from pairs of opposite shifts.
* [Tiling-fiber orbit–stabilizer census](https://github.com/eliottcassidy2000/math/commit/c5e3b376d181c03254c8e7ffdae50cf7c009ad98) suggested separating the affine census from the sum condition needed for physical realization.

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
function find(m,budget){
 const N=4*m,X=[0,5],counts=new Uint8Array(N),R=[],stat=Array(10).fill(0);
 let num=0;const hist=Array(budget+1).fill(0);
 const ds=Array.from({length:N},(_,x)=>Array.from({length:N},(_,y)=>{
  let a=Math.abs((x>>2)-(y>>2));a=Math.min(a,m-a);return 4*a+((x^y)&3);
 }));
 counts[5]=1;
 function go(i,score){
  const t=X.length;stat[t]++;
  if(t===9){num++;hist[score]++;if(true)R.push(X.slice().sort((a,b)=>a-b));return;}
  for(let y=i;y<=N-(9-t);y++){
   if(y===5)continue;
   let q=score,k=0;const D=ds[y];
   for(;k<t;){
    const r=D[X[k++]];const a=counts[r]++;
    q+=r<4?4*a+1:2*a;
    if(q>budget)break;
   }
   if(q<=budget){X.push(y);go(y+1,q);X.pop();}
   while(k)counts[D[X[--k]]]--;
  }
 }
 go(1,0);
 return {m,budget,num,hist,stat,R};
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function classNC(m,R){
 const A=new Map(),trans=[[1,2,3],[1,3,2],[2,1,3],[2,3,1],[3,1,2],[3,2,1]];
 for(const D of R){
  let best;
  for(let a=1;a<m;a++)if(gcd(a,m)===1)for(const u of trans)for(const z of D){
   const S=D.map(x=>4*((a*((x>>2)-(z>>2))+m*m)%m)+(([0,...u])[(x^z)&3])).sort((x,y)=>x-y).map(x=>String(x).padStart(2,"0")).join(" ");
   if(best===undefined||S<best)best=S;
  }
  A.set(best,(A.get(best)||0)+1);
 }
 return [...A].sort();
}
function score(m,D){
 const c=Array(4*m).fill(0);for(let i=0;i<D.length;i++)for(let j=i+1;j<D.length;j++){
  const a=Math.abs((D[i]>>2)-(D[j]>>2));c[4*Math.min(a,m-a)+((D[i]^D[j])&3)]++;
 }
 return [c.reduce((a,x,i)=>a+(i<4?x*(2*x-1):x*(x-1)),0),c.slice(1,4).join(""),c.slice(4).filter(x=>x>1).join("+")];
}
function classC(N,R){
 const A=new Map();for(const D of R){
  let best;
  for(let a=1;a<N;a++)if(gcd(a,N)===1)for(const z of D){
   const S=D.map(x=>(a*(x-z)+N*N)%N).sort((x,y)=>x-y).map(x=>String(x).padStart(2,"0")).join(" ");
   if(best===undefined||S<best)best=S;
  }
  A.set(best,(A.get(best)||0)+1);
 }
 return [...A].sort();
}
for(const [m,want,ways,classes] of [[19,3,32,1],[21,2,516,8]]){
 const a=find(m,want);
 const C=classNC(m,a.R), h={};
 if(a.num!==ways||a.hist.some((n,i)=>i<want&&n>0)||C.length!==classes)throw Error(m);
 for(const [s] of C){const t=score(m,s.split(" ").map(Number));const k=t[1].split("").sort().join("")+":"+t[2];h[k]=(h[k]||0)+1;}
 console.log("noncyclic",m,a.stat,h,C);
}
for(const [N,num] of [[82,520],[84,1136]]){
 const a=scan(N,1);if(a.num!==num||a.hist[0])throw Error(N);
 const ant=a.best.filter(D=>D.some(x=>D.includes((x+N/2)%N)));
 const C=classC(N,a.best),A=classC(N,ant),ok=([s])=>gcd(s.split(" ").reduce((u,v)=>u+Number(v),0),gcd(9,N))===1;
 if((N===82&&(ant.length||C.length!==14))||(N===84&&(ant.length!==62||A.length!==3||C.length!==53||C.filter(ok).length!==23||A.filter(ok).length)))throw Error("classes "+N);
 console.log("cyclic",N,a.stat,C.length,A,C.filter(ok).length);
}
```
