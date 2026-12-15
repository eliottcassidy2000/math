# The original gap cap costs one extra actual-prime deletion

Combine the lag-frontier [uncapped rejection test](https://github.com/eliottcassidy2000/math/blob/51f3267e5f204f5bfce575ce3c18fd29bc7ef64f/research/gilbreath_deletion_lag_jump_decoder_20261215.md) with the [distinct-tape and pinned counts](https://github.com/eliottcassidy2000/math/blob/55de55ec85ba32ad2d26e21fb512d770255d7f08/research/nemenyi_gilbreath_64_cell_prime_deletion_and_pinned_counts_20261215.md). Keep the source window's own maximum prime gap as a repair cap, rather than minimizing the new gap independently of the window. Matching uses actual retained primes in order; no replacements are inserted.

## Finite result

First 20,000 odd-prime starts, with q=64 and depth 63 counted from the half-gap row:

- **Parity 0, 14 deletions:** the only uncapped starts are 42,751 and 42,767. Each original gap cap is 60, but the least retained cap is 66. Neither is feasible at its original cap.
- **Parity 0, 15 deletions:** 18 starts pass the uncapped test. Exactly one, **16,883**, preserves its own cap, **34**. There are **132** distinct retained tapes in this window at that cap; all keep both original endpoints. Thus the exact sampled minimum is 15 with the cap and remains 15 with both endpoints pinned. All smaller budgets than 14 were already excluded outright in the uncapped test.
- **Parity 1:** the original minimum of **16** deletions is unchanged. Five of the six uncapped starts preserve their own cap: 135,599 and 195,973/195,977/195,991/195,997. Counting (source window, retained tape) gives **344,760**; every tape retains both endpoints. The window at 128,831 needs a cap of 60 instead of its original 42.

The 32-cell comparison is different: the minimum deletion budgets remain 6 and 5. At those budgets preserving the original cap gives six starts and 232 tapes for parity 0, and one start and three tapes for parity 1, all endpoint pinned. In particular the previously global 32-cell cap of 28 at the start 3,371 requires enlarging that window's original cap of 22, so that attractive example drops out.

## Counting with the cap

Compute the source cap B for each candidate window. Use the uncapped frontier only as a rejection filter. Set the split to the first retained right-hand index s, so a tape is counted once. For each pair of most recent indices, count valid paths with each arm's next gap ≤B. Carry separately the paths starting at the left endpoint. At the last pair, check the gap from the last left index back to s, and accept into the pinned count only if the last right index is the original last prime. This does not assume that the uncapped farthest-frontier comparison preserves a cap.

## Replay

Use the functions `build` and `pass` and the prime sieve from the [uncapped decoder](https://github.com/eliottcassidy2000/math/blob/51f3267e5f204f5bfce575ce3c18fd29bc7ef64f/research/gilbreath_deletion_lag_jump_decoder_20261215.md#replay); append:

```js
function census(a,q,k,c,p,B){
 const N=2*q+k,T=p.slice(a,a+N),eq=(i,j)=>(((T[i]^T[j])>>1)&1)===c;
 let U=0n,V=0n;
 for(let s=q;s<=q+k;s++){
  let D=new Map;for(let i=0;i<=s-q;i++)if(eq(i,s))D.set(i*N+s,[1n,i===0?1n:0n]);
  for(let h=1;h<q;h++){
   const E=new Map;
   for(const [code,[w,z]] of D){
    const i=Math.floor(code/N),j=code%N;
    for(let ii=i+1;ii<=s-q+h&&T[ii]-T[i]<=B;ii++)
     for(let jj=j+1;jj<=N-q+h&&T[jj]-T[j]<=B;jj++)if(eq(ii,jj)){
      const K=ii*N+jj,[u,v]=E.get(K)??[0n,0n];E.set(K,[u+w,v+z]);
     }
   }
   D=E;
  }
  for(const [code,[w,z]] of D){const i=Math.floor(code/N),j=code%N;if(T[s]-T[i]<=B){U+=w;if(j===N-1)V+=z;}}
 }
 return [U,V];
}
for(const [q,c,k,raw,want,pinned] of [
 [32,0,6,10,6,232],[32,1,5,1,1,3],[64,0,14,2,0,0],[64,0,15,18,1,132],[64,1,16,6,5,344760]
]){
 const R=build(x,q,k,c),D=new Int32Array((k+1)**2);
 let h=0,f=0,U=0n,V=0n;
 for(let a=0;a<20000;a++)if(pass(R,a,q,k,D)){
  h++;const T=p.slice(a,a+2*q+k), B=Math.max(...T.slice(1).map((z,i)=>z-T[i]));
  const [u,v]=census(a,q,k,c,p,B);
  if(u)f++;U+=u;V+=v;
  if(q===64&&c===0&&k===15&&u&&(p[a]!==16883||B!==34))throw Error("witness");
 }
 if(h!==raw||f!==want||U!==BigInt(pinned)||V!==U)throw Error([q,c,k,h,f,U,V]);
}
```

These are counts on finite edited tapes. They do not imply a cap or a bound on constant runs for the unedited primes.
