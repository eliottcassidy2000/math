# Paired checkerboard chamber probes reject nonuniversal squares with probability at least 1/4

The [two-random-sign-layer atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/f3097d6b342c76f614e48ce0b72beb62336cf0ba/abstract-concepts/gilbreath-two-sign-layer-random-test-all-odd-primes.md) gives the uniform bound 15/128 for two independent draws from one sampler. Using two *different* coefficient profiles raises the bound to 1/4 over every odd prime power, at every depth, with no false positives. The two final sign rows remain independent. This is a test over genuine chamber formulas, not over consecutive prime windows. It does not bound runs in the actual fold.

Write the backward signed coefficient step as T(b)=(b_0,b_1-b_0,...,-b_last), followed by independent coordinate signs. As in the atlas, every prescribed sequence of these signs is realized by a genuine strict chamber: reconstruct each parent by taking signed differences of the prescribed smaller row and choosing an additive offset sufficiently large. Start at length one. Whenever b has no zero mod p, choose its signs greedily from left to right so adjacent entries are distinct mod p. Since p is odd and these are units, one of the two next signs is always legal. This ensures T(b) has no zero mod p.

At the last step choose this greedy b of length r−1, and pair it with b'_i=(-1)^i b_i. Read the squares using T(b) and T(b'), each with independently uniform final signs. Call the first the dense profile. Its entries are all units. Both profiles have integral endpoint coefficients ±1. Their coefficient squares differ modulo p at *every* interior site, by ±4b_i b_(i−1). This is the checkerboard pairing: swap the adjacent sign ratio at every interior site by one global sign assignment on a path. It uses the same labeled-port distinction as the [physical route archive](https://github.com/eliottcassidy2000/math/blob/fe279d78cdd6d26350e05a876a6b794652bef179/05-knowledge/results/chanpak_physical_routes_20261115/README.md), not an identification with Hamiltonian path counts. In contrast to the [common composite strip](https://github.com/eliottcassidy2000/math/blob/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9/research/gilbreath_shared_composite_fold_strip_linear_depth_20261214.md), the selected dense row here is allowed to depend on the prime.

Remove the common valuation v from the input and work at effective precision s=a−2v for modulus p^a. If s≤0 all squares vanish. Otherwise:

1. If there are at least two unit input entries, condition on the other final signs of the dense probe. Its four remaining squares are (c±u±v)^2 modulo p, with u,v nonzero. No atom can have more than three of the four outcomes: if all agree, first varying the sign of u forces both c+v and c−v to vanish. Thus every atom is ≤3/4. The independent second read agrees with probability ≤3/4, even if it is deterministic. A disagreement mod p is a disagreement at effective precision.
2. If the only unit is interior, the coefficient squares differ at that site, so the two reads disagree mod p for *every* choice of final signs.
3. If the only unit is at one endpoint and the other entries vanish at effective precision, every chamber gives the same square. Otherwise let k≥1 be the least remaining valuation off that endpoint, write the primitive input as x_e e+p^k y, and read the square mod p^(k+1). Normalize the dense row by its signed endpoint (±1), which does not change its square, and condition on that sign and all but one final sign at a unit of y. The two possible values differ by a unit times p^k: the coefficient of the linear correction is 2x_e and the dense coefficient is a unit. The agreement probability is at most 1/2.

These cases prove the guarantee and rederive the endpoint-only universal classification at effective precision. The first branch is sharp for this particular paired scheme: at p=3 and r≥4 let the input have one endpoint and two interior units, all others zero. Every interior coefficient of the complementary profile vanishes mod 3 (the two neighboring signed units in the dense predecessor had to be distinct). Its square is always 1; the dense signed sum of three units has square 1 with probability 3/4. This does not assert a minimax bound for all paired schemes. Independent repetitions of the pair leave miss probability at most (3/4)^k.

The exhaustive replay below checks 44,235 input profiles (including universal ones) over 3, 5, 9, and 25. It is not a prime-data scan.

```js
function rows(r,p){
 const step=C=>[C[0],...C.slice(1).map((x,j)=>x-C[j]),-C.at(-1)];
 const dense=C=>{const A=C.slice();for(let i=1;i<A.length;i++)if((A[i]-A[i-1])%p===0) A[i]=-A[i];return A};
 let b=[1];while(b.length<r-1)b=step(dense(b));
 b=dense(b);return [step(b),step(b.map((v,i)=>i%2?-v:v))]
}
function replay(r,q,p){
 const [A,B]=rows(r,p),mod=x=>(x%q+q)%q;let good=0,bad=0,min=1,extreme;
 for(let v=0;v<q**r;v++){
  let u=v;const x=A.map(()=>{const z=u%q;u=(u-z)/q;return z});
  let s=1;while(s<q&&x.every(a=>a%(s*p)===0))s*=p;
  const effective=q/s**2, live=x.map(a=>effective<=1?0:(a/s)%effective);
  const pos=live.map((a,i)=>a?i:-1).filter(i=>i>=0);
  const universal=pos.length===0||pos.length===1&&(pos[0]===0||pos[0]===r-1);
  const dist=C=>{const n=Array(q).fill(0);for(let w=0;w<(1<<r);w++){
   const t=mod(C.reduce((h,a,i)=>h+((w>>i)&1?-a:a)*x[i],0));n[mod(t*t)]++;
  }return n};
  const a=dist(A),b=dist(B);
  const reject=1-a.reduce((h,k,i)=>h+k*b[i],0)/4**r;
  if(universal){if(reject!==0)throw Error("false alarm");good++}
  else{ if(reject<1/4)throw Error("bound");bad++;if(reject<min){min=reject;extreme=x}}
 }
 return {r,q,good,bad,min,extreme};
}
for(const [q,p] of [[3,3],[5,5],[9,3],[25,5]])for(let r=2;r<=(q<=5?6:q===9?4:3);r++)console.log(replay(r,q,p));
```
