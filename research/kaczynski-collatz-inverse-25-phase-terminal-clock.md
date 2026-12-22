# The 25-phase terminal clock for common odd inverse transport

[Hadamard's variable-depth stopping cover](https://github.com/eliottcassidy2000/math/commit/b96563b9b1fa7cf8071aa5f568778689d721ba6e) improves the additive part of the 11/5 bound to 26/5. We can improve it further, without using more ternary digits, by retaining a finite remaining-depth phase in [the 3^10 min-plus potential game](https://github.com/eliottcassidy2000/math/commit/d68891511a2fcac26465c8bbd9fb5482fd0bb5dd).

**Theorem.** A unit endpoint admits h unit-preserving odd inverse letters in at most floor((11h+19)/5) shortcut inverse steps, uniformly in h. The same policy works for the entire common-endpoint bank under the congruence hypotheses of the previous note. It uses one state mod 3^11, and a remaining-depth clock capped at 47, with a 25-phase periodic tail. No finite initial-depth cutoff on h is assumed.

## Proof by componentwise monotone domination

Use the exact same inverse transitions k=1..10 and the same 3^10 state bank. For budget charge 5k-11, define Q_0(a)=0 and let

    Q_h(a)= max_(x=a mod m) min_(k valid) (5k-11 + Q_(h-1)(z)).

Here x ranges over the three lifts modulo 3m and z=(2^k x-1)/3 mod m is required to be a unit. **Do not take max with zero:** the observer now knows how many inverses remain, so a negative tail cost may subsidize the current step. This is a finite-horizon game allowing adversarial fresh digits. The update operator is monotone in its full state vector.

Exact enumeration of all 39366 unit states gives the *componentwise* inequality Q_48<=Q_23, and the scalar maximum over h=0..48 and all states is 19. The full scalar sequence is

    0,9,13,17,16,15,19,18,17,16,15,14,18,17,16,15,14,18,17,16,15,14,18,17,16,15,14,13,17,16,15,14,18,17,16,15,14,13,17,16,15,14,18,17,16,15,14,13,17

Monotonicity implies Q_(48+j)<=Q_(23+j) for every j>=0; hence repeated subtraction of 25 reduces any remaining depth >=48 without increasing its bound. This is an all-order upper bound, not just an observed repeating scalar maximum. The folded clock chooses Q_h for h<=47 and Q_(23+((h-23) mod 25)) for h>=48. At the rollover the transition uses Q_47 and is dominated by Q_23. All other transitions obey the finite recurrence. Choosing an attaining inverse at each actual lift telescopes to Q_h(a) after h inverses. In particular the finite-clock strategy proves the stated budget in physical integer arithmetic, not just on a residue graph.

## Exact replay

```js
let m=3**10,M=3*m,K=10,T=new Int32Array(M*K);T.fill(-1);
for(let x=1;x<M;x++)if(x%3){let u=x;
 for(let i=0;i<K;i++){u=(2*u)%M;if(u%3===1&&((u-1)/3)%3)T[K*x+i]=(u-1)/3}
}
let Q=new Int32Array(m),H=[Q],maxs=[0];
for(let h=1;h<=48;h++){
 let N=new Int32Array(m),mx=-Infinity;
 for(let y=1;y<m;y++)if(y%3){
  let z=-Infinity;
  for(let x=y;x<M;x+=m){let best=Infinity;
   for(let i=0;i<K;i++){let t=T[K*x+i];if(t>=0)best=Math.min(best,5*(i+1)-11+Q[t])}
   z=Math.max(z,best)
  }
  N[y]=z;mx=Math.max(mx,z)
 }
 Q=N;H.push(Q);maxs.push(mx)
}
for(let y=1;y<m;y++)if(y%3&&H[48][y]>H[23][y])throw Error("not dominated");
if(Math.max(...maxs)!==19||maxs.join()!=="0,9,13,17,16,15,19,18,17,16,15,14,18,17,16,15,14,18,17,16,15,14,18,17,16,15,14,13,17,16,15,14,18,17,16,15,14,13,17,16,15,14,18,17,16,15,14,13,17")throw Error("scalar check");
```

## Archive transfer, with scope

- [October cat-map Pisano audit](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/04-computation/experiments/catmap_modular_20261022/audit_S55/a_pisano.py): the integral marked return is stricter than an eigenvalue or scalar return; here the 25-phase folding uses full vector dominance, not a recurrence in maximum costs.
- [Square-sum two-slice stitches](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/research/square-sum-chord-infinite-optimal-two-slice-stitches.md): collapsed paths retain named ports before the local repair. The folded clock likewise retains the named residue state and only collapses the length coordinate.
- [Balanced Petersen-Golay outer pentad](https://github.com/eliottcassidy2000/math/blob/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3/05-knowledge/results/petersen_golay_balanced_syndrome_outer_pentad_20261211.md): a coarse register (unlabeled matching there) suffices for a specified decision but not for all coordinate recovery. Here length modulo 25 beyond the collar suffices to preserve a certified cost, not to recover the entire optimal finite-depth word.

Neither the exact forward-ballot nor a universal descent condition follows from this transport certificate. The useful new resource is both shorter certified cost and a smaller finite live register than an exponentially large full terminal-address table for each h.
