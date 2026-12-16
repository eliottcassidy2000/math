# Collatz phase vetoes: keep only shared digits, then glue them exactly

The [fixed (32,32) pair](https://github.com/eliottcassidy2000/math/blob/fac9dd3cedb92a8b33d7832809c85f8493f7000c/research/collatz-third-fresh-square-join-exclusion-69.md) survives, and [only landings 4 and 5 remain through length 75](https://github.com/eliottcassidy2000/math/blob/6610e56ecb71de5d9506eb987185a5796a653db5/research/collatz-third-square-join-later-blocks-excluded-through-75.md). The reduction below upgrades the shared exponent gate if every individual prime leaves a survivor. It does not assert a new depth exclusion.

For any one tape and marked rung, each integrality, exact dyadic rung, ternary phase, and prime-square reader returns a finite set A_i of allowed exponent residues mod its true clock modulus m_i. Use the actual [dyadic rung classes](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) for a fixed rung. A relaxed tail, if used, stays a separate case and cannot certify existence. A genuine seed gives **one** integer exponent satisfying all the rows.

Project A_i to g_i=lcm over j≠i of gcd(m_i,m_j). This keeps just the prime-power digits seen by another row. The projection is exact for simultaneous feasibility: any compatible choice of projected residues can lift each row separately to a member of A_i. Those lifts agree on every gcd(m_i,m_j), so generalized CRT glues them. Conversely any original global exponent projects to such a choice. This is the shared-address principle from the [Erdős #600 named overlap test](https://github.com/eliottcassidy2000/math/blob/607feff98ab61e9542f08d4437f2ce682541cedf/research/erdos600-schlafli-exact-two-link-reuse-flow.md), not another square test on independently chosen seeds.

## Detect when a maximum spanning tree is enough

For each prime p and digit level a≥1 let S_(p,a) be the set of rows whose modulus is divisible by p^a. Use only sets with at least two rows. Give the edge ij of the complete row graph weight equal to the number of these labeled sets containing i and j (equivalently, count prime factors of gcd(m_i,m_j) with multiplicity). A tree in which every digit set induces a connected subtree exists **iff** a maximum spanning tree has total weight `sum_(p,a)(|S_(p,a)|−1)`. Each induced forest contributes at most that many edges; equality in the total forces equality in every digit set. This is the same threshold-connectivity check as in [conductor seam gluing](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3cee640d2fcd145614d5e9e4758b5a28bd7b07f1/sources/project04-conductor-max-spanning-forest-and-switching-minor.md), with a separate connectivity requirement for each shared digit.

On such a tree sweep from the leaves. A parent residue survives a child exactly when its projection mod gcd(m_i,m_j) belongs to the child's surviving image. Hash the image and intersect across children. Edge agreement then implies agreement on every shared digit along its connected subtree, so the final root set is nonempty exactly when the common exponent exists. If the maximum weight falls short, retain the missing joint checks; the general replay below uses all of them.

Pair-by-pair compatibility cannot replace the tree test. The three rows `(6,{0,1}), (10,{0,1}), (15,{6,10})` have a solution on each pair, but not jointly. The first two equate the bits at 2, 3 and 5; the third reverses the last two. This is the same kind of transitivity cost as the three-link omitted-column obstruction in the Erdős thread. A possible common exponent modulo this finite bank is still only local compatibility, never a proof of an actual third square.

## Compact exact replay

```js
function join(rows) {
 const gcd=(a,b)=>b?gcd(b,a%b):a, mod=(a,b)=>(a%b+b)%b;
 // Omit private digits: project each reader to its shared separator.
 const B=rows.map(([m,A],i)=>{
  let g=1n;
  for(let j=0;j<rows.length;j++)if(i!==j){const v=gcd(m,rows[j][0]);g=g/gcd(g,v)*v;}
  return [g,[...new Set(A.map(x=>mod(x,g)))]];
 });
 const M=B.length,x=Array(M).fill(null);
 function go(k){
  if(k===M)return x.slice();
  let cand=null,q=-1;
  for(let i=0;i<M;i++)if(x[i]===null){
   const [m,A]=B[i], F=A.filter(a=>x.every((v,j)=>v===null||(v-a)%gcd(m,B[j][0])===0n));
   if(!F.length)return null;
   if(cand===null||F.length<cand.length){q=i;cand=F;}
  }
  for(const a of cand){x[q]=a;const out=go(k+1);if(out)return out;x[q]=null;}
  return null;
 }
 return go(0);
}
const X=[[6n,[0n,1n]],[10n,[0n,1n]],[15n,[6n,10n]]];
if(join(X)!==null||X.some((_,i)=>join(X.filter((_,j)=>i!==j))===null))throw Error("cycle");
let seed=13;
function rn(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let i=0;i<5000;i++){
 const R=Array.from({length:2+rn(5)},()=>{const m=2+rn(14);return [BigInt(m),Array.from({length:m},(_,j)=>j).filter(()=>rn(4)===0).map(BigInt)];});
 const m=R.reduce((s,[n])=>s*n/gcd(s,n),1n);
 let out=false;for(let e=0n;e<m&&!out;e++)out=R.every(([n,A])=>A.includes(e%n));
 if(Boolean(join(R))!==out)throw Error("CRT "+i);
}
```
