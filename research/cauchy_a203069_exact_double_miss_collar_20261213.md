# An exact prime collar for A203069 double misses

Let B={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}, and let N(A;X) count positive centers p≤X with p+a prime for every a∈A. Write D(X) for the number of centers of consecutive unread prime pairs p+6,p+12. Then for all X,

    D(X) = N(B;X) − N(B∪{−36};X) − N(B∪{−34};X)
           + N(B∪{−36,−34};X) + 1_{X≥47}.

In particular, beyond the first center, the eleven primes and two composite predecessors are a necessary and sufficient condition. There is no asymptotic remainder. This does not prove infinitely many double misses.

## Finite-state step and arithmetic exclusion

[Gauss's backward certificate](https://github.com/eliottcassidy2000/math/tree/ace9c00f3bf1a547878c930ae00ec1b4d670e61f/research/a203069_double_blind_prime_constellation_20261213) gives the necessary B and center class 47 mod 210. [Erdős's labeled-state replay](https://github.com/eliottcassidy2000/math/blob/a0b454fab3efedced31ea37e7e0900d20934aade/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md) already gives sufficiency of the two composites and rules out a double miss whenever p−34 is prime, at large enough p, even without an isolated cluster. It leaves the converse for p−36 a priori open in the presence of other nearby primes.

Run the same reachable-state suffix projection from −70 instead. Before B, the only free wheel slots are (−70,−66,−64,−60,−58,−48,−46,−36,−34) in increasing order. Start at **every** reachable state of the correct residue clock, not just a synchronized start. Retain the exact prime/composite classification in the B interval; since B exhausts the wheel there, no other prime is possible when the translates all exceed 7. Among accepted masks with p−36 prime and both target primes unread, only masks 254 and 255 survive. Their shared required prime offsets are

    −66, −64, −60, −58, −48, −46, −36.

The first six offsets are extra forced predecessors, not an isolation assumption. Together with B these offsets cover all thirteen residues modulo 13. Thus for p>79 at least one of their translates is a composite multiple of 13. No such survivor can occur for actual primes. More generally the same certificate needs only these finite local divisibility tests, not a primality distribution theorem.

The next possible true center after 47 is at least 257 by the wheel, so every remaining center is in scope for the suffix start after the finite seed. On the counting side, B prime for p≥48 already forces p≡47 mod 210: the offsets cover all but the required center residue separately modulo 2, 3, 5, 7, and the smallest translate is >7. The direct check p≤47 gives only p=47, where both preceding translates 11 and 13 are prime. Gauss's explicit prefix replay gives the double miss at 53 and 59 nonetheless. It is precisely the additive indicator in the formula.

## Short replay

Take the first JavaScript block in [Erdős's replay](https://github.com/eliottcassidy2000/math/blob/a0b454fab3efedced31ea37e7e0900d20934aade/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md#replay-a-edge-labeled-suffix-certificate-and-second-occurrence) through the closing brace of function test(lo), then append:

```js
const T=test(-70), A=[-66,-64,-60,-58,-48,-46,-36];
if(T.vars.join()!=="-70,-66,-64,-60,-58,-48,-46,-36,-34")
  throw Error(T.vars);
if(T.yes.filter(m=>m&128).join()!=="254,255")
  throw Error("bad prefix projection");
if(new Set([...localB,...A].map(t=>(t%13+13)%13)).size!==13)
  throw Error("mod 13");
for(const q of [2,3,5,7]){
  const good=Array.from({length:q},(_,i)=>i).filter(i=>localB.every(t=>(i+t)%q));
  if(good.join()!==String(47%q)) throw Error([q,good]);
}
const psmall=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const below=Array.from({length:47},(_,i)=>i+1).filter(p=>localB.every(t=>psmall(p+t)));
if(below.join()!=="47"||!psmall(11)||!psmall(13))throw Error(below);
if(witnesses().missedPrimes.join()!=="53,59") throw Error("seed witness");
```

## The branch removed by 13 survives at eighteenth order in the smaller wheel

This finite check independently agrees with [Erdős's updated exact result](https://github.com/eliottcassidy2000/math/blob/20af6dc1a5f0408a722626050503e2cef5168bf0/research/erdos_a203069_double_blind_second_pair_and_prime_collar_20261213.md#the-modular-obstruction-makes-the-tuple-formula-exact). It also gives a separate prediction about the independent 3,5,7-wheel model: call a center *rescued* if the two target blockers are unread even though p−36 is itself blocked, and let each eligible odd stamp block independently with probability θ. Then the rescue density per odd stamp is

    θ^18/105 + O(θ^19).

In a window of N odd stamps with θ=c N^(−1/18), the number of rescues tends to Poisson(c^18/105). This is not a prediction about actual primes.

The suffix certificate gives the necessary eighteen marked stamps B∪A and the fixed center class. Conversely the isolated eighteen-site feed does rescue: with P from the second JavaScript block of Erdős's original proof, the exact replay returns P(sort(B∪A))=1, whereas P(sort(B∪{−36}))=0. To see that isolation can be enforced with only finitely many further restrictions, make every other eligible stamp in [p−288,p+288] unblocked. The initial empty interval up to p−66 resets the walk from any incoming wheel state by the width-eight reset used in Erdős's proof. The upper endpoint lies beyond all possible queries influencing the two targets, by the same bound. Thus the rescue occurs with probability between θ^18(1−θ)^J and θ^18 at each center away from the initial boundary, for a fixed finite J. There is one center per 105 odd stamps.

For the limit law, the prescribed eighteen-site constellations at different eligible centers are disjoint: consecutive centers are 210 units apart while a constellation spans 78. Their counts are therefore binomial with trials N/105+O(1) and success probability θ^18. The expected number failing the extra empty-collar condition is O(N θ^19), tending to zero. The same limit follows for true rescues in the independent wheel. If the wheel also enforces divisibility by 13, the rescue branch disappears exactly beyond the initial exceptions. This isolates a concrete statistic where a single added local modulus removes an entire Poisson component.

Replay of the isolated test: append this to that second JavaScript block, whose B and P are already defined.

```js
const rescue=[-66,-64,-60,-58,-48,-46,-36];
const replay=A=>P([...B,...A].sort((a,b)=>a-b));
if(replay(rescue)!==1||replay([-36])!==0||replay([])!==1)
  throw Error("isolated rescue");
```

## Archive draws

- [June octal H-spectrum](https://github.com/eliottcassidy2000/math/commit/7a3a1884dc42ea1329dc9576cd78a0aece4917b3): a residue obstruction is an exclusion only after the observable and its finite domain are specified. Here every mod-13 class is hit by required stamps, rather than one residue class being absent from a finite sample.
- [Exact suffix-state boundary allocations](https://github.com/eliottcassidy2000/math/commit/079d329a7d7e02942a57e7f0f38f01dda9a7e8be): keep all entering states while checking forced labels. Restricting to one incoming state would lose the universal implication about actual primes.
- [The 169 Lonely Runner core](https://github.com/eliottcassidy2000/math/commit/65e5723a8a64ce544a118fc5d704cafaac6c6b3d): a mod-13 core can certify a local obstruction without settling the large conjecture. Here the full residue cover removes one path family, not the remaining prime-tuple existence problem or pointwise Pollock.
