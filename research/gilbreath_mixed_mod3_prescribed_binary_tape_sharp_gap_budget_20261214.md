# Mixed mod-three strips with any prescribed Rule 90 input tape

This strengthens [the majority-mode result](https://github.com/eliottcassidy2000/math/blob/fce2883f036f94cab3d491691c3e37b8cdeae797/research/gilbreath_third_difference_mod3_majority_two_modes_20261214.md): impose the entire binary tape at the same time, with an exact minimum full-gap cap, minimum span, and sharp worst-case loss over all tapes. Work with odd integer labels above 3 that avoid 3, unless expressly referring to prime realizability. No statement about the distinguished wall is inferred.

## Exact joint envelope

Fix n≥3, x_i∈{−1,+1} modulo 3 with no monochromatic triple, c∈{−1,+1}, and an arbitrary sequence of odd residues modulo 2^s, s≥1. Let M=3·2^s and let a_i be the unique label residue mod M satisfying both prescriptions. The goal is strictly increasing labels p_i in those classes with |g_(i+1)−g_i|≡c mod 3 for all i, where g_i=p_(i+1)−p_i. Thus the third absolute differences vanish mod 3.

Write r_i=a_(i+1)−a_i mod M and let b_i be its least *positive* representative, using M at zero. For each adjacent gap pair, orient its edge from the required smaller gap u to the larger gap v. The sign of g_(i+1)−g_i is c times the majority sign of (x_i,x_(i+1),x_(i+2)): the difference mod 3 equals the sum of those three residues, which is the majority sign. Put w_uv equal to the least positive representative of r_v−r_u mod M.

The coordinatewise least gap word is
    D_v = max over directed paths i→…→v of (b_i + sum of edge weights).
Include the zero-length path. Each summand has residue r_v mod M. Necessity follows by traversing a directed path and positivity at its source. Conversely D_v≥D_u+w_uv holds by appending the edge, since an oriented path is acyclic. Starting from any sufficiently large p_0 in its prescribed class and adding D realizes all congruences and signs. Consequently max D is the exact minimum cap and sum D the exact minimum span, attained by the same word. Both are computable by one topological pass. Equality in one coordinate need not determine the others.

There is also an exact census under a fixed cap B. Pick signed potentials λ_i congruent to r_i mod M by starting at any gap index and imposing λ_v−λ_u=w_uv on each edge (possible because the undirected comparison graph is a path). Write g_i=λ_i+M t_i. The entire space is then isotone integer assignments t_u≤t_v with individual intervals ceil((1−λ_i)/M)≤t_i≤floor((B−λ_i)/M). This is closed under coordinatewise min and max. Counting along the underlying path takes one prefix or suffix sum per step on the bounded integer ranges. The move generalizes to any forest of marked comparisons with consistent congruence differences. On graphs with undirected cycles one cannot assert the potential census without checking the signed cycle sums.

## Sharp precision surcharge, and an exact binary separation

Let d_c=4 for c=+1, and d_c=2 for c=−1, the least positive even representatives of c. With only mod 3 and oddness marked, the modulus is 6 and each edge weight is d_c. Let b_i^(6)∈{2,4,6} be the positive gap representative. For a *fixed* ternary word and c, maximizing over all mod-2^s labels gives the exact worst optimal cap
    max over directed paths i→…→v of [ b_i^(6) + (M−6) + length·(d_c+M−6) ].
For any lift, b_i≤b_i^(6)+M−6 and w≤d_c+M−6. To attain the bound on a maximizing path, first assign its starting gap residue to attain the upper b_i, then recursively assign the rest of the gap residues on that path to attain the upper edge increment. Any compatible choice of gap residues mod M is obtainable from a label tape by summing from one odd label; the other gaps are free. Conversely the best cap over tapes is exactly the modulus-6 cap by taking the residues of its minimum solution. These are sharp optimizations over tapes, not independence assumptions on primes.

The worst over all mixed ternary words of n labels is
    M + (n−2)(d_c+M−6).
Take a period-three ternary word having majority c and start with two equal residues. The required gap comparisons all rise, the initial gap can be M, and every step can have the largest allowed increment. For M=12, residues (1,5,1,1) at c=−1 have exact minimum gap word (28,20,12); forgetting the mod-four tape gives (10,8,6). The discrepancy is a literal cap price, not a probabilistic loss.

In particular at s=2 the labels (p_i−1)/2 mod 2 can be assigned arbitrarily, independently of the mixed ternary word and c once the cap grows. The half-gap parity is the first Pascal difference of this tape, and every subsequent half-even parity row is the next Pascal difference. On a finite strip the first parity difference is surjective onto binary words of length n−1, since one initial label bit and cumulative XOR lift any prescribed differences. This separates the data exact explanations must carry: the binary update and the ternary comparison orientation can coexist with unrestricted binary input, but the least magnitude budget depends jointly on both. The cap and the true successor condition are where the arithmetic enters.

## Conditional consecutive-prime transfer, with no cap claim

For a particular finite D word and fixed initial residue mod M, take cumulative offsets H_j (H_0=0) and scale by T>0 with T≡1 mod M and divisible by all primes ≤n other than 2,3. At 2,3 the selected labels are units in the prescribed starting class; at small other primes the selected offsets coincide, and at primes greater than n there are too few selected offsets to fill the wheel. For each unselected odd position between first and last offsets, choose a distinct new prime larger than the span and n, with starting class forcing that position composite. These classes do not hit selected offsets. Along the combined progression the selected affine forms are admissible. Dickson would therefore give consecutive primes with exactly the scaled gaps and both prescribed residue tapes. Scaling preserves c and the signs. It need not preserve the proven optimal cap, and no unconditional occurrence claim is made.

## Three unrelated archive draws

- [Anchored Schur–Newton certificate](https://github.com/eliottcassidy2000/math/commit/f04a310312bc497638d8c5f0c4f8eeff82a41a66): remove a chamber-dependent forced factor before testing the residual. Here the prescribed residue is removed before counting monotone integer slack.
- [Aliquot divisor arity versus compression](https://github.com/eliottcassidy2000/math/commit/6c5510f607e1abf7d4a7a563bc2a5a0429ffc9b9): retaining a factor-pair witness is stronger than retaining an equal sum. Here the magnitude and comparison sign have different realization guards.
- [Squarefree Stern tournament-apex balance](https://github.com/eliottcassidy2000/math/commit/71b4f0ae6936b4103a86ac52f5a4197715072fff): its Kloosterman part factors over CRT but representative parity does not. Here CRT also factors the labels but not a bound on gaps or comparison differences.

## JavaScript replay

```js
const m=(x,M)=>((x%M)+M)%M;
function envelope(x,c,M){
 const r=x.slice(1).map((a,i)=>m(a-x[i],M)),d=r.map(a=>a||M),E=[];
 for(let i=0;i+1<r.length;i++){
  const t=m(c*(x[i]+x[i+1]+x[i+2]),3);
  if(!t)return null;
  const u=t===1?i:i+1,v=2*i+1-u;
  E.push([u,v,m(r[v]-r[u],M)||M]);
 }
 for(let j=0;j<r.length;j++)for(const [u,v,w] of E)d[v]=Math.max(d[v],d[u]+w);
 return {d,r,E};
}
let N=0,K=0;
for(let n=3;n<=8;n++)for(let a=0;a<4**n;a++){
 let b=a; const x=Array.from({length:n},()=>{const z=[1,5,7,11][b%4];b>>=2;return z;});
 for(const c of [1,-1]){
  const R=envelope(x,c,12);if(!R)continue;N++;
  const {d,r,E}=R,B=Math.max(...d);
  if(d.some((g,i)=>m(g,12)!==r[i])||E.some(([u,v,w])=>d[v]-d[u]<w))throw Error("construction");
  if(n>5)continue;
  let span=Infinity;
  function brute(g){
   const i=g.length;
   if(i===r.length){
    if(E.some(([u,v,w])=>g[v]-g[u]<w))return;
    if(g.some((z,j)=>z<d[j]))throw Error("not least");
    span=Math.min(span,g.reduce((a,b)=>a+b,0));return;
   }
   for(let z=r[i]||12;z<=B;z+=12)brute([...g,z]);
  }
  brute([]);if(span!==d.reduce((a,b)=>a+b,0))throw Error("span");
  K++;
 }
}
if(N!==50336||K!==1440)throw Error("totals");
console.log({mixedTapes:N, exhaustiveGapWordsForTapes:K});
```
