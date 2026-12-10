# A constructive linear voltage budget for minimum Cayley domino covers

2026-12-10. Extends the [minimum cover and subgroup test](https://github.com/eliottcassidy2000/math/commit/572f77c1d54389eb784004e948771c786287a2cf) and complements [Euler's contraction criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796936018876499). Fix the omitted link and work on the resulting single path of L links. At each link there are Q candidate dominoes; for each adjacent pair the forbidden transitions form a permutation. A state-word is legal exactly when it avoids those transitions. Each link carries a state-dependent voltage. In the Cayley application this is a mark on the selected domino, not a claim about a nonabelian path voltage unless that path voltage actually factors in this order.

**Theorem.** Let Q≥3 and put s=4,3,2 for Q=3,4,≥5 respectively. For additive voltages in a cyclic group of prime order p, let M be the number of links with nonconstant marks modulo p. The cover voltages for this fixed omitted link occupy at least min(p,1+ceil(M/s)) residues. In particular M≥s(p−2)+1 suffices for every residue (also for p=2). The all-residue guarantee has linear worst-case order in p: mark at most one state by 1 at each of M rich sites, all other marks 0, and no legal word can occupy more than M+1 residues. The bound depends on no spectral gap of the marks; in particular it tolerates pairs of phases only 2π/p apart.

## Proof and reusable glue rule

Choose the richest residue class of link indices modulo s. At each chosen link keep two states with unequal marks. We will fix every other state so that *every* selection from these two-state palettes is legal. More generally suppose the two palette sizes at the ends of a gap are a and b. With one buffer, avoid the union of the a forbidden images from the left and b forbidden preimages from the right; a+b<Q suffices. With two buffers, the allowed sets at the two buffers have sizes ≥Q−a and ≥Q−b. Positive sizes with at least one size ≥2 suffice because one transition is forbidden from each state and to each state. With three or more buffers, a,b<Q suffices: choose permissible first and last buffer states and connect them by at least two transitions, which is always possible for Q≥3, since for two transitions the middle slot avoids at most two states. The corresponding outer tails extend one state at a time, first avoiding the images (or preimages) of the nearest palette, then avoiding a singleton.

For size two these rules allow every gap at least s: Q≥5 makes a+b=4<Q, Q=4 allows two buffers, and Q=3 allows three. Thus there is one common fixed buffer choice. The reachable voltages contain one translate of the sumset of at least ceil(M/s) two-element sets. For a nonempty proper subset S of the group, translating by a nonzero difference cannot leave it invariant, since the difference generates the whole prime-order group. Adding a two-element set therefore increases its cardinality by at least one until full. This proves the bound and constructs witnesses. When M=0, at least one legal word exists by extending greedily. With larger palettes, the same glue rules give a union-free sumset certificate; [Cauchy–Davenport](https://web.math.princeton.edu/~nalon/PDFS/null2.pdf) gives the lower bound min(p,1+Σ(|Aᵢ|−1)), counting distinct marks in each palette rather than just states. No citation is needed for two-element palettes.

**Composite and ordered marks.** The palette proof itself never uses the group being prime or commutative. It embeds the exact ordered product of the variable palettes and fixed buffers; in a nonabelian deck group the fixed buffer factors can be gathered on one side by conjugating the later palettes by appropriate fixed prefix products. This is a literal product-set inclusion, not an inference from generating the group. In a composite cyclic group, if each chosen pair realizes the same difference d up to sign, the resulting arithmetic segment fills its coset after ord(d)−1 chosen sites. No Fourier lower bound is needed for these certificates.

**Witness algorithm.** Over a finite abelian voltage quotient H, a direct transfer check costs O(L Q |H|) ring additions/subtractions: for each layer and residue store the aggregate number of prefixes ending at all previous states, and subtract the unique forbidden predecessor to get the new per-state count before shifting by its voltage. Retaining nonzero layers permits backtracking. The cheap sufficient construction instead fixes only the buffers and backtracks in the one-dimensional sumset of palette marks. Neither route makes a claim about all vertex-transitive graphs or about unmarked Hamilton endpoints.

## Exact replay

450 randomized permuted path checks; 367 satisfy the full-coverage threshold by the chosen palette count. The exact reachable sets are independently computed by the ordinary state recursion, without the palette restriction.

```js
let seed=1776936018, checks=0, products=0;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n}
function perm(Q){const p=Array.from({length:Q},(_,j)=>j);for(let j=Q-1;j>0;j--){const k=rnd(j+1);[p[j],p[k]]=[p[k],p[j]]}return p}
function bridge(Q,P,i,j,A,B){
  const rec=(k,path)=>{
    if(k===j)return path.every((_,t)=>t<path.length-1||B.every(b=>P[j-1][path[t]]!==b))?path:null;
    for(let a=0;a<Q;a++){
      if(k===i+1?A.some(t=>P[i][t]===a):P[k-1][path.at(-1)]===a)continue;
      const r=rec(k+1,[...path,a]);if(r)return r;
    }return null;
  };
  if(j===i+1)return A.every(a=>B.every(b=>P[i][a]!==b))?[]:null;
  return rec(i+1,[]);
}
for(const Q of [3,4,5,6,7]) for(const p of [2,3,5,7,11,17]) for(let t=0;t<15;t++){
  const s=Q===3?4:Q===4?3:2,L=3+rnd(70),P=Array.from({length:L-1},()=>perm(Q));
  const W=Array.from({length:L},()=>Array.from({length:Q},()=>rnd(p)));
  const rich=W.map((r,i)=>r.some(x=>x!==r[0])?i:-1).filter(i=>i>=0);
  const groups=Array.from({length:s},(_,j)=>rich.filter(i=>i%s===j)).sort((a,b)=>b.length-a.length);
  const I=groups[0],blocks=I.map(i=>[0,W[i].findIndex(x=>x!==W[i][0])]);
  if(!I.length)continue;
  const fixed=Array(L).fill(-1);
  for(let a=1;a<I.length;a++){
    const j=I[a],i=I[a-1],b=bridge(Q,P,i,j,blocks[a-1],blocks[a]);if(!b)throw Error("bridge");
    b.forEach((x,k)=>fixed[i+1+k]=x);
  }
  for(let i=I[0]-1;i>=0;i--)fixed[i]=Array.from({length:Q},(_,x)=>x).find(x=>(i===I[0]-1?blocks[0]:[fixed[i+1]]).every(y=>P[i][x]!==y));
  for(let i=I.at(-1)+1;i<L;i++)fixed[i]=Array.from({length:Q},(_,x)=>x).find(x=>(i===I.at(-1)+1?blocks.at(-1):[fixed[i-1]]).every(y=>P[i-1][y]!==x));
  const C=W.reduce((a,w,i)=>a+(fixed[i]>=0?w[fixed[i]]:0),0)%p;
  let vals=new Set([C]);for(let k=0;k<I.length;k++)vals=new Set([...vals].flatMap(v=>blocks[k].map(x=>(v+W[I[k]][x])%p)));
  let D=W[0].map(x=>new Set([x]));
  for(let i=1;i<L;i++)D=W[i].map((x,b)=>new Set(D.flatMap((a,j)=>P[i-1][j]===b?[]:[...a].map(v=>(v+x)%p))));
  const actual=new Set(D.flatMap(x=>[...x]));
  if(![...vals].every(v=>actual.has(v))||vals.size<Math.min(p,1+I.length))throw Error("voltage");
  if(I.length>=p-1){if(actual.size!==p)throw Error("full");products++} checks++;
}
console.log({checks,fullCoverageCases:products});
```
