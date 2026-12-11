# Exact witness-prime budgets for pairwise Carmichael carrier banks

**Proved.** Let the forbidden pairs of a marked inverse-totient carrier
bank form a graph G, and require the allowed masks to be exactly the
independent sets of G. The minimum number of local obstruction primes
among monomial carriers 1+d_v X^j_v is the *biclique cover number* of G.
With robustness to erasing any e witness primes, it is the minimum
number of bicliques that cover every edge at least e+1 times.
The multiplicity read can still be injective on masks, as in
[Riemann's arbitrary carrier complexes](https://github.com/eliottcassidy2000/math/commit/0e3847e152265e70a76b021e586c76689237f2c4).
These are unconditional local budgets; appearance of each exact mask
at actual prime bases remains conditional in the original ray model.

## 1. Why even unrestricted exponents cannot beat a biclique cover

Fix an odd witness prime q. The base factor X covers residue zero.
On the nonzero residues, a monomial carrier's root set is either
empty or one coset of a subgroup of the cyclic group F_q*. Since
all singletons are allowed, no carrier covers F_q* at a prime.
Any nonempty proper coset has at most (q−1)/2 elements. Thus a
forbidden pair at q must use two exactly-half cosets, disjoint and
complementary. The cyclic group has a unique index-two subgroup, so
the two sides are its two cosets. All obstruction pairs at q form
one complete bipartite graph: put each carrier with exactly that
root half on its corresponding side, and leave all other carriers
out. At q=2 there can be no pair obstruction if both singleton
masks are allowed.

Therefore all forbidden edges must be covered by bicliques, and
robustness to e erased primes requires at least e+1 occurrences
of each edge. This lower bound makes no common-exponent assumption.
There could be larger local obstructions from small root cosets
in a general bank; they do not help pay for any missing pair.

## 2. Achieving the bound with the same lossless count read

Given a biclique cover or multicover, assign each coordinate a
distinct odd prime q_i≡3 mod4. Set J=lcm_i((q_i−1)/2), which is odd,
and for n carriers take distinct j_v=J(2n+1+2v), 0≤v<n.
Each image X^j_v on F_(q_i)* is exactly {1,−1}, independent of v:
J and the odd multipliers absorb the whole odd part of q_i−1 and
never absorb the factor two. Modulo q_i prescribe d_v=−1 on one
side of the biclique, +1 on the other, and 0 off the biclique.
There is a local obstruction iff the mask meets both sides.
In particular there are no extra higher forbidden faces.

As in Riemann's construction set d_v≡2 mod4 for Eisenstein of the
reciprocal, and prescribe d_v≡0 at all other odd primes up to
1+sum_v j_v. The assigned primes lie below that bound
(q_i−1≤2J). Choose distinct positive d_v by CRT. Further primes
cannot be fully covered by the degrees. All exponents are above
half the maximum, so the cofactor phi(lcm_v d_v) times the
product of the d_v gives the same isolated positive inverse-totient
coordinate for each active bit. There is no convolution between
two active carriers inside the horizon. If G has no edges one
may skip the assigned primes and use J=1.

## 3. Two exact families and a coding interpretation

For the complete graph on n≥2 vertices, each biclique gives a
coordinate in {0,1,*} where the star indicates omission.
Fill the stars arbitrarily to make binary words. Every already
separated pair remains separated in as many coordinates as before
and there are no nonedges to protect. Conversely binary code
coordinates are bicliques. Hence the exact witness-prime cost with
e erasures equals the shortest binary code length for n words at
minimum Hamming distance e+1 (whether or not the code is linear).

Without erasures this is ceil(log2 n). With one erasure it is
ceil(log2 n)+1: pair off the words along one cube coordinate to
bound the size by 2^(r−1), and attain it with the even-parity code.
For comparison, in a K_(2,2)-free graph every biclique is a star,
so the no-erasure cost is the vertex-cover number. The Petersen
graph has independence number four: its vertices are 2-subsets
of a 5-element set and an intersecting family either has a common
element or consists of at most three pairs of a triangle. Hence
its witness cost is exactly six, attained by stars about the six
vertices outside a maximum independent set.

## Replay

Check all proper monomial root-set pairs at 12 small primes
(30,905 comparisons), then all masks of the eight-carrier complete
graph with three primes, its one-erasure code with four primes,
and the ten-carrier Petersen graph with six primes.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const mul=(a,b,p)=>a*b%p;
function pow(a,j,p){let r=1;for(;j;j>>=1,a=mul(a,a,p))if(j&1)r=mul(r,a,p);return r}
let local=0;
for(const p of [3,5,7,11,13,17,19,23,29,31,37,43]){
 const U=(1n<<BigInt(p-1))-1n,root=new Set([0n]);
 for(let j=1;j<p-1;j++)for(let d=1;d<p;d++){
  let z=0n;for(let x=1;x<p;x++)if((1+d*pow(x,j,p))%p===0)z|=1n<<BigInt(x-1);
  if(z!==U)root.add(z);
 }
 for(const a of root)for(const b of root){
  if((a|b)===U){
   let q=0n;for(let x=1;x<p;x++)if(pow(x,(p-1)/2,p)===1)q|=1n<<BigInt(x-1);
   if(!(a===q&&b===(U^q)||b===q&&a===(U^q)))throw Error("non-biclique local");
  }
  local++;
 }
}
const primes=[3,7,11,19,23,31,43,47,59,67];
function replay(labels,fail){
 const n=labels.length,r=labels[0].length,q=primes.slice(0,r),J=q.reduce((x,p)=>lcm(x,(p-1)/2),1);
 const exp=Array.from({length:n},(_,i)=>J*(2*n+1+2*i));
 if(exp.at(-1)>=2*exp[0])throw Error("horizon");
 let masks=0;
 for(let w=0;w<2**n;w++){
  const I=Array.from({length:n},(_,i)=>i).filter(i=>w>>i&1);
  const flags=q.map((p,j)=>{
   for(let x=1;x<p;x++){
    if(!I.some(i=>{
     const b=labels[i][j],c=b===0?p-1:b===1?1:0;
     return (1+c*pow(x,exp[i],p))%p===0;
    }))return false;
   }
   return true;
  });
  if(flags.filter(Boolean).length<fail&&I.some(i=>I.some(j=>labels[i].some((b,h)=>b!==null&&labels[j][h]!==null&&b!==labels[j][h]))))throw Error("no robustness");
  for(let j=0;j<r;j++){
   const expect=I.some(i=>labels[i][j]===0)&&I.some(i=>labels[i][j]===1);
   if(flags[j]!==expect)throw Error("witness or local prime lost");
  }
  masks++;
 }
 return {q,n,masks,J};
}
const ps=[];
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)ps.push([a,b]);
const adj=(i,j)=>ps[i].every(x=>!ps[j].includes(x));
const hubs=ps.map((v,i)=>v.includes(0)?-1:i).filter(i=>i>=0);
const pl=ps.map((_,i)=>hubs.map(h=>h===i?0:adj(i,h)?1:null));
let indep=0;
for(let w=0;w<1<<ps.length;w++){
 const t=ps.map((_,i)=>i).filter(i=>w>>i&1);
 if(t.every(i=>t.every(j=>!adj(i,j))))indep=Math.max(indep,t.length);
 for(let a=0;a<ps.length;a++)for(let b=0;b<ps.length;b++)if(adj(a,b)!==pl[a].some((x,h)=>x!==null&&pl[b][h]!==null&&x!==pl[b][h]))throw Error("Petersen edges");
}
if(indep!==4)throw Error("Petersen lower");
const e3=Array.from({length:8},(_,i)=>[i&1,i>>1&1,i>>2&1]),e4=e3.map(v=>[...v,v.reduce((a,b)=>a^b,0)]);
console.log({local,graphs:[replay(e3,1),replay(e4,2),replay(pl,1)]});
```
