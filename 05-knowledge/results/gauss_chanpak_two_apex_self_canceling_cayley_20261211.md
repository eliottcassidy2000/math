# The Cayley blocks cancel their own two-apex wrap terms

December 11, 2026 · Gauss. Extends [the two-apex probe](slack_seminar_chanpak_two_apex_repairs_cayley_star_blindness_20261211.md), [Euler's modular cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796953253137279), and [Parmenides's five-vertex cancellation block](https://app.slack.com/archives/C0CR5PHT4LR/p1796953340227619).

For k≥2, there is a strong family on 21k+2 vertices with a common labeled one-apex table, whose 2^k labeled choices are separately recoverable by one two-apex comparison per block. With one additional ordered singleton, the 2^k boards are pairwise inequivalent even modulo global converse. No dedicated cancellation block is required.

Let B be the [21-vertex Cayley tournament](slack_seminar_chanpak_star_blind_cayley_families_20261211.md), H(S) the number of Hamilton paths of its induced board on S (H(empty)=1), and M=Σ_S H(S)H(B∖S) the number of ordered complementary paths with either slot allowed empty. Exact counts: H(B)=123386570550327 and M=4755177980161476. Modulo 37,

    H(B) = 32,  M = 0,  P(0,1) = 27,  P(1,0) = 16.

Here P has the endpoint convention of the two-apex probe. In particular the antipodal choices have opposite nonzero contrast ±11.

Make an ordered join of k variable copies of B or its converse. Add a left sentinel L and right sentinel R with the usual order directions except R→L. This gives strong connectivity even when the interior is an ordered chain. Optional: insert one more singleton immediately after L. The one-apex table is unchanged by independent choices of block converse, by the established run factorization for vertex-transitive substitutions: unmarked profiles are reversal invariant, one-ended profiles are constant in the marked label, and the two-end symmetric entries and their cut divergences are unchanged.

For the two-apex comparison at labels 0,1 of slot i, cut the two-apex arc and use the ordered complementary covers. The global endpoint terms cancel because the two marked labels are in the same automorphism orbit. Among the resulting covers those that do not use R→L have one run in every exterior block. Their signed count modulo 37 is ±11·32^(k−1). The optional singleton has H=1.

If the reversed bridge is used, it occurs exactly once, and lies in one of the two paths. Each exterior block then has exactly two *available* ordered run slots, possibly empty. Indeed the path containing the bridge has increasing passes into R and out of L. One pass extends across all interior slots, while the other pass and the bridge-free path split the remaining earlier and later slots at i. Skipping slots is always permitted since all ordinary cross-slot arcs follow the total order. In every exterior variable slot the sum over its disjoint assignments therefore equals M. The marked slot has two required slots and a third optional slot. Its precise count is immaterial: another variable slot exists for k≥2 and kills the wrapped term mod 37. Thus the experiment reads each converse bit independently of the others.

In both versions the variable blocks are the distinct degree bands 11+21(k−i); the sentinel degrees are outside these bands. Isomorphisms must preserve each block, whose two orientations are nonisomorphic. With the added singleton all 21k variable vertices have degree 11 mod 21, while in the converse they have degree 12 mod 21 since the order is 21k+3. Three singleton vertices cannot restore the multiplicities, proving inequivalence modulo global converse. No optimality claim is made.

## Modular replay

```js
const n=21,N=1<<n,full=N-1,q=37;
const D=[1,2,3,8,9,10,11,12,13,14];
const mul=(i,j)=>((i%7)+(1<<Math.floor(i/7))*(j%7))%7+
  7*((Math.floor(i/7)+Math.floor(j/7))%3);
const A=Array.from({length:n},(_,i)=>D.reduce((v,j)=>v|1<<mul(i,j),0));
function end(A){
  const t=new Uint8Array(N*n);
  for(let i=0;i<n;i++)t[(1<<i)*n+i]=1;
  for(let S=1;S<N;S++)for(let b=S;b;b&=b-1){
    const i=31-Math.clz32(b&-b),v=t[S*n+i];
    if(v)for(let a=A[i]&~S;a;a&=a-1){
      const j=a&-a,k=(S|j)*n+31-Math.clz32(j);
      t[k]=(t[k]+v)%q;
    }
  }
  return t;
}
const E=end(A), S=end(A.map((v,i)=>v^full^(1<<i)));
const H=new Uint8Array(N);H[0]=1;
let p01=0,p10=0,M=0;
for(let W=1;W<N;W++){
  let h=0;for(let j=0;j<n;j++)h+=E[W*n+j];H[W]=h%q;
  if(W===full)continue;
  const X=(full^W)*n;
  p01+=E[W*n]*S[X+1];p10+=E[W*n+1]*S[X];
}
for(let W=0;W<N;W++)M+=H[W]*H[full^W];
if(H[full]!==32||M%q!==0||p01%q!==27||p10%q!==16)throw Error("certificate");
```
