# Late wheel failures after growing mod-4 tests with named sampling phases

The [normal-word obstruction](https://github.com/eliottcassidy2000/math/blob/a9173e6a50af651a4cd52c89e01656cfd2910cc5/research/littlewood-gilbreath-late-wheel-failure-with-normal-mod4-words.md) defeats every fixed mod-4 word frequency while keeping the gap ratio asymptotic to one. Its pulse construction also works with the following stronger simultaneous tests. Set (L_N=\log_2(\log\log N)). Fix any ε>0. For all sufficiently large prefix lengths N, the **same** synthetic continuation has the following property:

- Choose any stride (1≤d≤L_N^{1/3}) and starting residue (a\bmod d).
- Choose any distinct offsets in a window of length at most ((1/2−ε)L_N), not necessarily consecutive.
- Read the mod-4 bits at those offsets from every admissible start (i≡a\bmod d), with the whole window in the prefix.
- The empirical frequency of each k-bit pattern differs from (2^{-k}) by (O(N^{-1/2})), uniformly over those choices.

The prefix through 19,999,999 and the wheel, gap asymptotics, and arbitrarily late first failure are as in the normal-word construction. The tape after that finite prefix is allowed to contain composites. These tests average over starts, even when their starting phase is named. They are not the sparse, address-specific XOR tests needed for the actual primes.

## A larger alphabet gives phase-exact words

Let B be a power of two. Take a cyclic order-m de Bruijn word on the alphabet of all B-bit blocks and unfold the symbols into bits. Its period is (P=B2^{Bm}), a power of two. For a fixed starting phase modulo B, a width-((m−1)B+1) window meets at most m consecutive blocks. Over one cycle the corresponding ordered m-block tuple is uniform. Therefore the window's bits, or any subset of them, have exact fair frequencies **separately at every phase modulo B**.

Now sample starts of a specified residue modulo d. The sampled positions within a period traverse one class modulo gcd(P,d), uniformly. If gcd(P,d) divides B, this class is a union of full phases modulo B and is still exactly fair. In particular this covers every d≤B, including even d. Merely starting from an ordinary binary de Bruijn cycle would only give the all-phase average directly.

## Put the block word on each plateau

Keep the wheel, guards, dyadic ramp exponents, and pulse of the linked construction. With its parameters (e_j=\lfloor\tfrac12\log_2\log(j+2)\rfloor) and ramp length proportional to (2^{e_j}), set, at sufficiently late stages,

    B_j = 2^floor(log₂(sqrt(e_j))),
    m_j' = floor((e_j − 2 sqrt(e_j))/B_j).

Use the block word as the desired site-bit word on plateau j. Choose the two-site modulation by XOR against the old site bit, whose period divides two on the plateau. The modulation period thus divides (P_j=B_j2^{B_jm_j'}). The guarded local binary-row argument does not depend on the word. The clipped-periodic Pascal support bound from the linked proof also applies unchanged; (P_j/2^{e_j}→0), so its total contribution through the pulse is still (o(H_j)). The old localized ramp charges, prime-like density, and mean-sized failing pulse therefore persist. Small early stages can use the old period-two constructions.

For a prefix ending in stage j, discard stages through floor(sqrt(j)) for the frequency count. The endpoint bounds in the linked construction give log N of order (j\sqrt{\log(j+2)}) and place all discarded sites within (\exp(O(\sqrt j\sqrt{\log(j+2)}))=N^{o(1)}). In the surviving stages (e_i≥e_j−O(1)=\tfrac12 L_N−O(1)). Thus (B_i\gg\sqrt{L_N}), and the available bit width ((m_i'−1)B_i+1) is at least (\tfrac12L_N−O(\sqrt{L_N})). All claimed tests are eligible, simultaneously, on every surviving plateau.

On each retained plateau drop starts whose windows touch a guard or ramp and drop the incomplete period of sampled starts at the plateau boundary. These losses taken in physical site indices are at most a constant times (\sum_{i≤j}(dP_i+J_i+L_N+1)), which is polynomial in log N. The inserted pulse contributes at most (O(L_N+1)) further affected starts; afterwards translation may complement every bit and may shift the starting phase in the old tape by one, neither of which changes the phase-exact calculation. Every complete remaining period contributes exact expected counts. The total discarded (N^{o(1)}) starts divided by the sample size (\asymp N/d) is (O(N^{-1/2})), uniformly in the specified tests.

This is an instance of the [first-hit shadow distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/65f0d4e690c5636a3d81344344c100712fecc94b/abstract-concepts/first-hit-shadow-and-microscopic-read-floor.md): even phase-sensitive aggregate statistics need not preserve the first failure. The finite replay below checks every full-width pattern count for 55 block-width/stride/phase cases; it is not a prime scan.

```js
function db(A,k){
 const a=Array(A*k+1).fill(0), out=[];
 function dfs(t,p){
 if(t>k){if(k%p===0)out.push(...a.slice(1,p+1));return;}
 a[t]=a[t-p];dfs(t+1,p);
 for(let j=a[t-p]+1;j<A;j++){a[t]=j;dfs(t+1,t);}
 }
 dfs(1,1);return out;
}
let checks=0;
for(const [B,m] of [[1,5],[2,4],[4,2],[4,3],[8,2]]){
 const w=db(2**B,m).flatMap(v=>Array.from({length:B},(_,i)=>(v>>i)&1));
 const W=(m-1)*B+1,P=w.length;
 for(let d=1;d<=B+3;d++){
   let g=1;while(d%(2*g)===0&&P%(2*g)===0)g*=2;if(B%g)continue;
   for(let r=0;r<g;r++){
      const ct=new Uint32Array(2**W);
      for(let i=r;i<P;i+=g){let v=0;for(let j=0;j<W;j++)v=2*v+w[(i+j)%P];ct[v]++;}
      if(ct.some(x=>x!==P/g/2**W))throw Error([B,m,d,r]);
      checks++;
   }
 }
}
if(checks!==55)throw Error("check count");
```
