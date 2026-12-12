# Signed Pfaffians read the hidden block order at optimal scale

2026-12-12 · Fermat. [Euclid's all-principal-minor classification](https://github.com/eliottcassidy2000/math/commit/b303a416cb26e983f1ec8b75ab77a4b46f3f2de8) has an extremal labeled nontransitive profile that hides (n−3)! switching classes up to reversal. It is the profile of one cyclic triple C and an otherwise transitive quotient. Here we recover the order without asking every pair separately.

**For q=n−3 quotient blocks, Θ(q log q) fixed, potentially large signed Pfaffian reads suffice and are necessary in order of growth. A fixed bank of reads involving at most b blocks each instead needs at least binom(q,2)/binom(b,2).** With large subsets one can retain any constant relative distance below 1/4, and asymptotically no bank of these subset probes can beat 1/4. This is about labeled observations with a specified frame, not ordinary unmarked tournament invariants.

## The exact read

Fix a root r outside C and switch its incident arrows to make r dominate. Normalize the remaining global reversal by prescribing the sign of a fixed internal arc of C. This fixes the cyclic orientation of C and leaves exactly the q! linear orders of its quotient blocks. Select one fixed representative per block, and fix a label order of these representatives. For a queried subset U of blocks, take its representatives in label order; if |U| is odd, prefix the root to make the matrix even. Read the sign of its Pfaffian in the normalized frame. This is a single binary output; it is not the unsigned principal determinant. For raw matrices the frame can be calibrated from the root incident signs and the marked internal arc.

The selected subtournament is transitive. In its true order every skew entry above the diagonal is +1, and its even Pfaffian is 1 by expanding on the first row (one excess positive term). Permuting to label order multiplies the Pfaffian by the permutation sign. Prefixing the root does not contribute an inversion. Therefore the read is exactly the parity of the inversions of the hidden order induced on U.

Explicitly, put x_ij=1 if the order of blocks i,j disagrees with their label order i<j. For query indicator u∈F₂^q, the returned sign is (-1)^P_x(u), where
     
    P_x(u)= Σ_(i<j) x_ij u_i u_j.
     
In this family, therefore, the signs of selected induced Pfaffians give evaluations of a homogeneous quadratic Boolean form restricted to permutation inversion vectors—a different matrix dictionary from the determinant profile.

## Large read banks: optimal scale and distance

The difference of two permutation readouts is a nonzero homogeneous quadratic. Choose a nonzero coefficient at i,j and fix the other variables. As u_i,u_j run over their four choices, the four outputs XOR to one, so at least one separates the two orders. Hence the full subset bank has relative distance at least 1/4. It is exactly 1/4 by taking two hidden orders that differ by a single adjacent transposition.

Under a uniformly random independently chosen bank of L subsets, any fixed pair's measured disagreement fraction falls below 1/4−ε with probability at most exp(−2ε²L). A union bound over binom(q!,2) pairs makes L=O(ε^(-2) q log q) sufficient for all pairs at once (for fixed ε, the subsets can also be chosen distinct at large q). Thus fewer than half the certified distance may be read incorrectly and still give unique recovery by nearest word. No efficient decoder is claimed. For noiseless queries there is also a deterministic greedy proof: some subset separates at least a quarter of the currently unresolved pairs, so after O(log(q!)) queries none remain. All choices can be made before seeing the unknown order. At least log₂(q!) bits are necessary.

To see the upper bound on relative distance for *any* subset bank, take four distinct blocks grouped into two ordered pairs. Compare one hidden order in which the two pairs are successive with the order after swapping those two pairs, keeping their own orientations and all other positions fixed. Only their four cross inversions change. The sign flips iff the query includes exactly one member of each pair. If the four labels are chosen uniformly without replacement, a query of size s separates this random trade with probability
     
    4 s(s−1)(q−s)(q−s−1) / [q(q−1)(q−2)(q−3)].
     
Maximizing in s gives at most 1/4+O(1/q). Averaging over the queries, some pair trade is separated by no more than that proportion. This proves that 1/4 is the asymptotic optimal fixed-bank separation in this sign-read model, not merely a lower bound furnished by random sampling.

## Why constant-size reads take quadratic cost

For any two labels there is an adjacent transposition on a hidden order that exchanges those labels and changes exactly their interblock arrows. A read depending only on a fixed induced chart that does not include both blocks cannot see that trade, whatever matrix formula it uses. Thus every pair of blocks must be covered; if a probe touches at most b blocks, it covers at most binom(b,2) pairs. With f mistakes allowed, each pair must be covered by at least 2f+1 probes. This lower bound is for fixed banks, not adaptive comparison sorting. It also does not turn a large Pfaffian into a cheap primitive computation: the savings are in **number of binary reports**, not input matrix entries read internally to evaluate each report.

## Replay

Direct Pfaffians of raw switched/reversed matrices, canonical frame normalization, and parity comparison on every subset and every order through six blocks give 50,360 reads. Check all 266,272 pairwise code distances and enumerate the double-pair trade probability through q=20.

```js

function* perms(a){if(!a.length)yield [];else for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>j!==i)))yield [a[i],...p];}
const pop=n=>n?1+pop(n&(n-1)):0;
function pf(M,L){if(!L.length)return 1;let s=0;for(let j=1;j<L.length;j++)s+=(j%2?1:-1)*M[L[0]][L[j]]*pf(M,L.filter((_,i)=>i!==0&&i!==j));return s;}
let reads=0,pairs=0;
for(let q=2;q<=6;q++){
 const ids=Array.from({length:q},(_,i)=>i),words=[];
 for(const p of perms(ids)){
  const pos=ids.map(i=>p.indexOf(i));
  // Block zero is the known cyclic triple, represented here by its first vertex.
  const block=[-1,0,0,0,...ids.slice(1)], N=block.length;
  const M=block.map((x,i)=>block.map((y,j)=>i===j?0:i===0?1:j===0?-1:x===y?((j-i+3)%3===1?1:-1):Math.sign(pos[y]-pos[x])));
  const d=block.map((_,i)=>((i*19+p[0]*3+p.at(-1))%5<2?-1:1)), rev=p[0]%2?1:-1;
  const raw=M.map((r,i)=>r.map((v,j)=>d[i]*d[j]*rev*v));
  const rooted=raw.map((r,i)=>r.map((v,j)=>(i?raw[0][i]:1)*(j?raw[0][j]:1)*v)),tau=rooted[1][2];
  const V=rooted.map((r,i)=>r.map((v,j)=>i&&j?tau*v:v));
  let w=0n;
  for(let s=0;s<2**q;s++){
   const u=ids.filter(i=>s>>i&1);let b=0;
   for(let i=0;i<u.length;i++)for(let j=i+1;j<u.length;j++)b^=+(pos[u[i]]>pos[u[j]]);
   const L=u.map(i=>i===0?1:i+3);if(L.length%2)L.unshift(0);
   if(pf(V,L)!==(b?-1:1))throw Error('read');
   if(b)w|=1n<<BigInt(s);reads++;
  }
  words.push(w);
 }
 let min=Infinity;
 for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){
  let x=words[i]^words[j],d=0;while(x){x&=x-1n;d++;}
  min=Math.min(min,d);pairs++;
 }
 if(min!==2**(q-2))throw Error('distance');
}
for(let q=4;q<=20;q++)for(let r=0;r<=q;r++){
 let all=0,odd=0;
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)if(a!==b)
 for(let c=0;c<q;c++)if(c!==a&&c!==b)for(let d=0;d<q;d++)if(d!==a&&d!==b&&d!==c){
  all++;if((a<r)!==(b<r)&&(c<r)!==(d<r))odd++;
 }
 if(odd!==4*r*(r-1)*(q-r)*(q-r-1)||all!==q*(q-1)*(q-2)*(q-3))throw Error('trade bound');
}
console.log({reads,pairs});
```
