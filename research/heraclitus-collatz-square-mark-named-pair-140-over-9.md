# Naming the cheapest two-mark redirections gives 140/9 moves per square mark

In the same ordinary positive primitive Collatz cycle model as the [31/2 bound](https://github.com/eliottcassidy2000/math/blob/55317052331808fbf010e76cffa4c8196263e182/research/heraclitus-collatz-square-mark-mod5-named-band-31-over-2.md), the number of odd steps k, halvings h, and square marks m obey

    9(k+h) ≥ 140m.

The 31/2 proof gave every two-mark redirection the same possible endpoints. The cost-39 redirection does not have free endpoints: it must pass through one specific intermediate exponent, 20. Keeping its phase adds just 18 arrows to the finite certificate.

## Exact state compression for the constrained pair

The [deferred-cost lemma](https://github.com/eliottcassidy2000/math/blob/e3718cf13bde89929935459f5b9ea8567b3472c3) says that every cost-12 gap uses the chronological exponent word (2,1,2,3) and must be paired with its successor, of cost at least 27 and initial exponent at least 20. For equality at 27, four odd steps are necessary, and the intervening valuations must all be 1: the next word is (20,1,1,1). The pairs are disjoint. Thus all pairs costing ≥40 can be free two-mark resets and only a cost-39 pair needs explicit transport.

Use the same modulus 1265=5·11·23, same single-gap graph through cost 23, and same exponent labels. Start a pair in the exponent-2 register. Transport the residue along the first word to y and test its exponent-20 square gate modulo all three primes. Then transport along (20,1,1,1) to z and test each known terminal exponent at z. As before, skip the terminal square test for the wildcard, checking only that there exists an admissible even exponent in the co-root screen. This is a relaxation: it never deletes a real cost-39 pair. Every explicitly linked edge has multiplicity two in the *mark count*, regardless of how many independent congruences certify it.

The certificate d has range [−76,0] on 10,121 states. There are 170,415 single-gap and 18 cost-39 pair arrows. Check d(j)−d(i)≤9n−140ℓ, where ℓ is 1 for a singleton and 2 for a pair. Untracked singleton gaps cost at least 24, allowing 216−140=76. Untracked pairs cost at least 40, allowing 360−280=80. Both cover the potential range. Telescoping proves the bound; neither equality on genuine cycles nor maximum sharpness of the relaxation is asserted.

## Replay amendment

Use the linked 31/2 replay with the full even representative range (through 74). Insert before `return {E,N,K};` inside the graph constructor:

```js
const step=(x,a)=>mod((3*x+1)*inv(pw(a,M),M),M);
const walk=(x,w)=>w.reduce(step,x);
const middle=(a,x)=>pr.every((p,i)=>{
  const B=pw(a,p);
  return S[i].has(mod(((B+3)*x+1)*inv(B,p),p));
});
const ok=c=>local(20,[1,1,1],c,81,3)&&local(20,[1,1,1],c,4096,2);
const known=ex.filter(ok);
const unknown=Array.from({length:37},(_,i)=>2+2*i)
  .some(c=>c>ex.at(-1)&&ok(c));
for (let x=0;x<M;x++) if (mark[0][x]) {
  const y=walk(x,[2,1,2,3]);
  if (!middle(20,y)) continue;
  const z=walk(y,[20,1,1,1]);
  for (const a of known) if (mark[a/2-1][z])
    E.push([ids(2,x),ids(a,z),39,2]);
  if (unknown) E.push([ids(2,x),N-1,39,2]);
}
```

In the relaxation use `[j,k,n,m=1]` and weight `q*n-p*m` for listed arrows; use reset allowance `Math.min(q*K-p,40*q-2*p)`. Independently verify the returned potential on **every** listed arrow at `p=140,q=9`, and verify the range against the reset allowance. The counts and extrema above are exact. This is the same discipline as a join with a named middle index: paying the correct aggregate cost cannot replace matching the actual middle phase.
