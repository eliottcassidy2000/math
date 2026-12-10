# The interleaved family covers every residue modulo every M coprime to 6

The [literal binary-word tournament family](hardy_interleaved_suffix_exponential_count_family_20261210.md) realizes every prescribed scalar Hamilton-count residue modulo any M coprime to 6. This includes all prime powers at primes ≥5 and their simultaneous CRT combinations. It is one common positive word of graft/suffix choices, not different words at different primes.

The proof is an exact pair of 2×2 identities, not a classification of finite subgroups. The general proof establishes coverage, not a logarithmic length bound for literal words. Finite breadth-first searches nevertheless find very short witnesses in the tested banks.

## Elementary moves from the two literal blocks

In R=Z/MZ, both M₀=[[1,2],[16,16]] and M₁=[[3,6],[24,24]] are invertible. Let G be their generated group. In the ambient ring Z[1/6] define
```
D = diag(2,1) = (2/3) M₁ M₀⁻¹,
A = [[1,2],[1,1]] = D⁴ M₀ / 16.
```
The scalar factors do not need to lie in G: the following two words are balanced in both A and D, so replacing each by the indicated scalar times an element of G cancels all scalars. Direct multiplication gives
```
A D A⁻¹ A⁻¹ D⁻¹ A = −[[1,0],[3,1]],
A D⁻¹ A⁻¹ A⁻¹ D A = −[[1,6],[0,1]].
```
Squaring gives elementary lower and upper shears L(6), U(12) in G. As 6 and 12 are units mod M, their powers give L(t), U(t) for every t∈R.

The full pair orbit is precisely the unimodular pairs (a,b), i.e. gcd(a,b,M)=1. Invertibility preserves unimodularity. For transitivity, choose t by CRT so a+tb is a unit: at each prime where b is nonzero, avoid the single forbidden class of t; at the other primes a is already nonzero. Upper then lower shears reduce the pair to (u,0) with u a unit. Lower, upper and lower shears send (u,0) to (u,1), then (1,1), then (1,0). Conversely every step can be inverted. The starting pair (1,4) is unimodular, and the pair (r−1,1) has first strong completion D+U=r for any target r mod M.

Finally, a group word over a finite ring can be made positive: replace each M_i inverse by the corresponding positive power M_i^(ord(M_i)−1). The resulting literal tournaments are strong after one final singleton graft. This substitution may be expensive; no bound for those inverse powers is used in the short-witness claims below.

There is an elementary O(log M) **signed-word** bound: conjugation by actual M₁M₀⁻¹ doubles the upper shear parameter, and conjugation by its inverse doubles the lower one. Binary Horner then builds any U(t) or L(t) using O(log M) signed generator letters from U(12), L(6). In particular, three shears send (1,4) to (r−1,1) via (1,0) and (1,1). This does not itself yield an equally short literal positive word.

## Exact shortest positive words for small moduli

Breadth-first search on (D,U) modulo M starts at (1,4) and uses just the two positive blocks. At each visited state the strong completion reads D+U. For first-hit depth m the vertex cost is 5m+4; the figures below are maxima of the minimal depths over all scalar targets, **within this construction**.

| M | Worst first-hit depth | Largest minimum vertex count |
|---:|---:|---:|
| 49 | 7 | 39 |
| 101 | 9 | 49 |
| 125 | 10 | 54 |
| 385 | 11 | 59 |
| 539 | 12 | 64 |
| 1001 | 13 | 69 |
| 1105 | 13 | 69 |

```js
function survey(M){
 const distance=new Int32Array(M*M);distance.fill(-1);
 const queue=new Int32Array(M*M), seen=new Int32Array(M);seen.fill(-1);
 let head=0,tail=1,left=M,last=0,max=0;
 const root=(1%M)*M+4%M;queue[0]=root;distance[root]=0;
 while(head<tail){
  const code=queue[head++],d=Math.floor(code/M),u=code%M,r=distance[code];
  const h=(d+u)%M;if(seen[h]<0){seen[h]=r;left--;if(r>max){max=r;last=h}}
  for(const [a,b] of [[d+2*u,16*(d+u)],[3*(d+2*u),24*(d+u)]]){
   const x=(a%M)*M+b%M;
   if(distance[x]<0){distance[x]=r+1;queue[tail++]=x}
  }
 }
 return {M,orbit:tail,left,max,last,vertices:5*max+4};
}
const mods=Array.from({length:100},(_,i)=>i+2).filter(M=>M%2&&M%3).concat([125,175,245,385,539,1001,1105]);
for(const M of mods){const z=survey(M);if(z.left)throw Error("missing residue");if([5,7,31,49,101,125,175,245,385,539,1001,1105].includes(M))console.log(z);}
```

This does not cover moduli with factors 2 or 3, and the small positive-word depths are not an asymptotic theorem. The next quantitative question is whether the directed two-letter walk reaches all scalar residues in O(log M) positive steps (or to find unavoidable longer obstructions).
