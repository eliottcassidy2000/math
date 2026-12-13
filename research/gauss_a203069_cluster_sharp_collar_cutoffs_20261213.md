# Tight double-miss clusters: minimum prime cutoff for simultaneous collar certificates

For a fixed normalized cluster shape S, choose, at each prime q≤z, at most one anchor residue modulo q. A residue is legal if it never divides any of the translated eleven core slots. It covers each marked collar slot which it does divide. The task is to cover all 2|S| named collars, minimizing the largest prime used. This differs from [Euclid's minimum-modulus objective](https://github.com/eliottcassidy2000/abstract-structures/blob/66e22d0d895b5a5d658bf6d32b089538afda2ccc/matrix-tournament/a203069-cluster-minimum-crt-moduli.md): one may accept additional small primes to avoid one expensive large prime.

For the minimum-span shapes from [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/2188722b2ce4e6154dc7e66b0eeece5998236826/matrix-tournament/a203069-double-miss-cluster-packing.md), the [independent residue-intersection replay](https://github.com/eliottcassidy2000/math/blob/f14afffaa6dcd3b63a0f3a425561af17dc85577a/research/gauss_a203069_joint_residue_cluster_packing_20261213.md), and [Riemann's extension](https://github.com/eliottcassidy2000/math/commit/27ed3eb4b6a0361e2cc507e3adfff1ef914ebd58), the exact cutoffs are:

| Number of centers | Minimum admissible span | Cutoff for each minimizer in source order |
|---:|---:|:---|
| 1 | 0 | 13 |
| 2 | 420 | 29 |
| 3 | 2,730 | 37, 37 |
| 4 | 10,500 | 37 |
| 5 | 17,430 | 71 |
| 6 | 32,340 | 71 |
| 7 | 64,050 | 89 |
| 8 | 77,910 | 73 |
| 9 | 139,230 | 89 |
| 10 | 154,140 | 83 |
| 11 | 188,790 | 83, 103, 101 |
| 12 | 212,940 | 109 |

In particular the optimal eight-center shape costs a *shallower* sieve than the optimal seven-center shape, and the eleven-center shapes tie in span but not in cutoff. These results concern CRT certificates at adjustable anchors, not the prime factorization of the collars at actually observed centers or the existence of that prime cluster.

**Exact decision rule.** At each unused prime, group marked collars by their forced residue and discard any group whose residue hits a core site. If an uncovered collar has no remaining provider, the partial choice cannot complete. Otherwise choose the uncovered collar with the fewest providers and branch over every one: any completion has to pick one of them. Picking a provider removes its entire group and marks its prime as used. Stop precisely when the uncovered set is empty. This is exhaustive by induction on the number of uncovered marks and avoids replacing the named groups with their cardinalities. Packets assigned to distinct primes glue by CRT; unassigned small primes can use any allowed core residue. The finite replay checks each claimed prime and the immediately smaller cutoff, which rules out all smaller cutoffs by monotonicity. A positive result makes the marked collars composite for all sufficiently large anchors in that progression. Actual occurrences still require simultaneous prime values of all core forms.

```js
const B=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12], wrap=(x,p)=>(x%p+p)%p;
const primes=n=>Array.from({length:n-1},(_,j)=>j+2).filter(q=>Array.from({length:Math.floor(Math.sqrt(q))-1},(_,i)=>i+2).every(i=>q%i));
const claims=[[[0],13],[[0,2],29],[[0,2,13],37],[[0,8,13],37],[[0,31,44,50],37],[[0,31,44,50,83],71],[[0,31,44,50,83,154],71],[[0,19,112,253,255,286,305],89],[[0,46,85,195,288,319,338,371],73],[[0,102,115,247,286,421,473,577,663],89],[[0,19,52,123,429,437,442,682,715,734],83],[[0,33,52,85,156,462,470,475,715,767,899],83],[[0,33,52,85,156,470,475,715,748,767,899],103],[[0,33,184,299,418,475,715,728,748,767,899],101],[[0,33,52,85,156,462,470,475,715,767,899,1014],109]];
const P=primes(503);
function coverAt(S,z){
  const C=S.flatMap(s=>B.map(b=>210*s+b));
  const K=S.flatMap(s=>[210*s-36,210*s-34]);
  const lists=K.map(()=>[]);
  for(let j=0;j<P.length&&P[j]<=z;j++){
     const q=P[j], bad=new Set(C.map(x=>wrap(-x,q))), cells=new Map();
     K.forEach((a,i)=>{const r=wrap(-a,q);if(!bad.has(r))cells.set(r,(cells.get(r)??0)|(1<<i));});
     for(const [r,m] of cells){const opt={q,r,m,bit:1n<<BigInt(j)};for(let i=0;i<K.length;i++)if(m&(1<<i))lists[i].push(opt);}
  }
  function seek(mask,used){
    if(!mask)return [];
    let pick=null;
    for(let i=0;i<K.length;i++)if(mask&(1<<i)){
      const O=lists[i].filter(o=>!(used&o.bit));
      if(O.length===0)return null;
      if(!pick||O.length<pick.length)pick=O;
    }
    for(const o of pick){const rest=seek(mask&~o.m,used|o.bit);if(rest)return [[o.q,o.r],...rest];}
    return null;
  }
  return seek((1<<K.length)-1,0n);
}

for(const [S,z] of claims){
  const w=coverAt(S,z);
  const C=S.flatMap(s=>B.map(b=>210*s+b)), K=S.flatMap(s=>[210*s-36,210*s-34]);
  if(!w || coverAt(S,z-1) || new Set(w.map(([q])=>q)).size!==w.length ||
      w.some(([q,r])=>C.some(c=>wrap(r+c,q)===0)) ||
      K.some(c=>!w.some(([q,r])=>wrap(r+c,q)===0))) throw Error('cutoff');
  console.log(S,z,w);
}

```
