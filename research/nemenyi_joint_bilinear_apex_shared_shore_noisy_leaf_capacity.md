# Joint bilinear digits: one shared shore and exact clean cost

In a supplied binary model, let x,y₁,…,y_m each be r-bit vectors and return all m digits
`F=(x·y₁,…,x·y_m)`. An adaptive probe may read any XOR over all input coordinates. This is a joint model for overlapping quadratic reads: the x shore is literally shared, and other shores are free and independent. It is not a statement that every bank of prime-window apices has this form.

**Clean cost:** exactly r+m adaptive probes. **With t wrong replies:** for fixed m,t the optimal adaptive cost is `r+t log₂(r)+O_{m,t}(1)` as r grows; for one lie and m≥2 every k-read strategy satisfies `2^(k−r)≥k+1` as well as k≥r+m. A fixed bank, by comparison, needs a binary linear distance-(2t+1) code on all (m+1)r input coordinates.

## Clean

Read x, then one linear form per requested output. Conversely the fraction of inputs giving the all-zero output is
`2^(−r)+(1−2^(−r))2^(−m)=(2^m+2^r−1)/2^(r+m)`.
Its numerator is odd. For an adaptive XOR tree of depth k, each nonempty leaf has uniform measure a multiple of 2^(−k), by rank of its affine answer constraints. This forces k≥r+m.

## Noisy capacity for a joint leaf

Write N=(m+1)r, and let K be the direction kernel of the queries along one fixed transcript. Each admitted coset of K must have constant F. Hence K is totally isotropic for each of the m polar forms. Let d be the dimension of the projection of K on x, and set K₀=K∩{x=0}. The y_j projection of K₀ is orthogonal to the d-dimensional x projection of K, for every j. Thus
`dim K≤d+m(r−d)≤mr`.
If the query rank is r+j, then dim K=mr−j.

The shifts a taking K to a constant coset form an affine set: their equations are B_i(a,v)=F_i(v) for v∈K, where B_i is the i-th polar form. Equations using vectors v with x=0 impose at least `ceil((mr−j−d)/m)` independent constraints on the x part of a: the span of all the separate y projections of K₀ has at least that dimension. Next take d basis vectors in the x projection, lifted to K. Their equations give md independent restrictions on the y parts of a, independent of the preceding x-only restrictions. Since
`md+ceil((mr−j−d)/m)≥r−floor(j/m)`,
the affine set of constant cosets in truthful *answer space* has dimension at most `J=j+floor(j/m)`.

Choose J or fewer pivot answer coordinates injecting that affine set. A t-lie transcript can see at most `V(J,t)=Σ_{i≤t} binom(J,i)` of its cosets: the truthful pivot answers still lie in a Hamming ball of radius t. Each coset has `2^(mr−j)` inputs. Pad the tree to k reads and count (input, transcript) incidences; each input has V(k,t) distinct transcripts. Therefore
`2^(k−r) ≥ V(k,t) / max_{j≥0}(2^(−j) V(j+floor(j/m),t))`.
For fixed t the denominator is bounded independently of r. At t=1 and m≥2 the denominator is exactly 1: `1+j+floor(j/m)≤2^j` (check j=0,1,2 and then use exponential growth). For m=1 this recovers the simpler, unsigned [single-digit leaf bound](https://github.com/eliottcassidy2000/math/blob/fcd712973ac9f7d0f289eb26b3cf5969571634a9/research/quadratic_apex_adaptive_lies_leaf_capacity_and_balanced_syndromes_20261215.md); the extra saving for m≥2 comes from enforcing the simultaneous constant-coset equations.

## Upper bounds and an example

Encode x with a linear distance-(2t+1) code of dimension r and query its encoded coordinates. For fixed t the power-sum construction in the single-digit result uses r+t log₂(r)+O_t(1) reads. With x known, the m requested outputs are now m linear forms, so query them through another distance-(2t+1) code, of dimension m. This proves the stated asymptotic. In a fixed bank every nonzero input difference changes some digit at some input, by the polar forms, so the Hamming distance requirement applies on the entire N-dimensional input; a code meets it.

For m=2 and one lie, the leaf inequality at r=64 requires at least 71 reads. A balanced systematic x opening with four check bits puts 68 replies in 15 classes, of size at most 5. If a nonzero syndrome occurs, three XORs locate the one bad reply and two compute the digits. If syndrome zero, a binary [5,2,3] code protects the two remaining linear forms (columns 1,1,2,2,3 in generator form). Thus the bound is **71–73 adaptive** versus **200 fixed**. The interval is not a claimed exact adaptive optimum. The [joint Pascal-run counts](https://github.com/eliottcassidy2000/each-problem/blob/27d3e96c54b924ee99c5b7c1fb52510f1fac1828/gilbreath/cap-three-joint-apices-run-parity-vector.md) motivate keeping jointly feasible digits, but they do not identify a given prime-window model with independent y shores.

### Exact finite validation of constant cosets
```js
let rng=123456789;
function rand(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return rng>>>0;}
function pop(x){let p=0;while(x){x&=x-1;p^=1;}return p;}
let kernels=0,nonempty=0,cosets=0,largestTight=0;
for(const [r,m] of [[1,2],[2,2],[2,3],[3,2]]){
 const N=(m+1)*r,L=1<<N,S=(1<<r)-1,F=[];
 for(let a=0;a<L;a++){
  let word=0;for(let j=0;j<m;j++)word|=pop((a&S)&((a>>((j+1)*r))&S))<<j;F.push(word);
 }
 if(F.filter(x=>!x).length!==2**(N-r-m)*(2**m+2**r-1))throw Error("clean bias");
 for(let z=0;z<1200;z++){
  let K=[0],seen=new Set(K),want=rand()%(N+1),isPure=(z&1)===0;
  for(let i=0;i<want;i++){
   let v=rand()&(L-1);if(isPure)v&=~S;if(seen.has(v))continue;
   let copy=K.map(x=>x^v);K.push(...copy);for(const x of copy)seen.add(x);
  }
  const checked=new Uint8Array(L);let total=0;
  for(let a=0;a<L;a++)if(!checked[a]){let same=true;for(const v of K){checked[a^v]=1;if(F[a^v]!==F[a])same=false;}if(same)total++;}
  kernels++;if(!total)continue;nonempty++;cosets+=total;
  const j=N-Math.log2(K.length)-r,cap=2**(j+Math.floor(j/m));
  if(j<0||total>cap)throw Error([r,m,K,j,total,cap]);if(total===cap)largestTight++;
 }
}
console.log({kernels,nonempty,cosets,largestTight});
```
