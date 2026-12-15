# A 160-row certificate for both representative apices through ten million

The [prospective reset and midpoint test](https://github.com/eliottcassidy2000/math/blob/3afe8bca3bcd417be8900e130ce6c72e9d3b8a50/research/gilbreath-prospective-64-fold-reset-and-midpoint-check.md) separates reducing the actual next gap to a parity representative from verifying those representatives. We can verify **both** reference apices to ten million without constructing the full triangle. The certificate is that one entire row of the odd-prime gap difference triangle, after enough folds, has values only 0 and 2 in full-gap units.

## A finite binary-tail induction

Write r_i(n) for the rightmost full-unit value at depth i in the prime prefix ending at p_n, where p_0=2. For 1≤i≤n−1, r_i(n) is even. When appending p_(n+1), the update starts at the even gap. For 1≤i≤n it assigns the current value to r_i(n+1) and then takes the absolute difference from the old r_i(n). The comparison at i=n is with the old apex, not with an ordinary interior value.

Fix D. Suppose the apices through n=D are 1, and for every scanned n>D the interior entry r_D(n) is 0 or 2. Then all interior entries r_i(n) with D≤i<n are 0 or 2, and every scanned apex is 1.

Indeed the old tail is initially empty. For each new n the supplied new r_D is binary, and updating against old tail entries preserves the set {0,2}. This reaches the last old interior entry. When folding against the old apex 1, either remaining even value gives 1. The proof is only an induction over the stated finite scan; the openness concerns whether a useful row retains that bound on arbitrary actual prime lengths.

For **both reference gaps** at each odd p_n, run the artificial midpoint gap 1 through the even centers up to depth min(D,n−1). If it reaches that point with value 1, a binary tail keeps it 1, then the final center 1 gives 0. By the [one-point equivalence](https://github.com/eliottcassidy2000/math/blob/3afe8bca3bcd417be8900e130ce6c72e9d3b8a50/research/gilbreath-prospective-64-fold-reset-and-midpoint-check.md#one-test-for-both-representatives), both reference gaps 0 and 2 give apex 1. Short prefixes simply run all their even centers directly.

## Exact result through 10,000,000

* 664,579 prime labels, giving 664,578 odd-prime endpoints.
* At D=160, no r_D above 2 after the base region, and no base apex failure.
* The odd midpoint had value 1 after min(160,n−1) folds at **every** endpoint. Thus both references have apex 1 throughout this finite run.
* The binary premise would not work unchanged at D=128: there were 21 hot entries, reaching 10. At depth 96 there were 556 hot entries, reaching 42. This matters because merging with a parity representative by depth 125 does not itself certify that representative.

## Replay (linear in the number of primes at fixed D)

```js
const M=10000000,D=160,S=new Uint8Array(M+1),P=[];
for(let p=2;p<=M;p++) if(!S[p]){
  P.push(p); if(p*p<=M) for(let j=p*p;j<=M;j+=p) S[j]=1;
}
const edge=new Int32Array(D+1);
let badBase=0,hot=0,badMid=0;
for(let n=0;n<P.length;n++){
  let x=P[n],m=1;
  for(let i=0;i<=Math.min(n,D);i++){
    let old=edge[i];
    edge[i]=x;
    if(i>=1&&i<n) m=Math.abs(m-x);
    x=Math.abs(old-x);
  }
  if(n>=1&&n<=D&&edge[n]!==1) badBase++;
  if(n>D&&edge[D]>2) hot++;
  if(n>=1&&m!==1) badMid++;
}
console.log([P.length,badBase,hot,badMid]); // [664579,0,0,0]
```

[Staircase survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) distinguishes the odd strand from its range; here the odd strand reaching 1 is the exact observed mark. [The shallow reset census](https://github.com/eliottcassidy2000/math/blob/82851db017a2a1450682e29dd9b3697f31dc5c8a/research/weil-gilbreath-genuine-shallow-reset-census-two-million.md) asks the complementary question of whether candidate inputs merge. [The mod-four hole ceiling](https://github.com/eliottcassidy2000/math/blob/e95c080a37daa46c8342f6b1033c6e5dbc76d0d3/research/weil-gilbreath-basin-parity-specific-hole-ceilings.md) concerns altered prefixes and does not imply binary tails. This finite certificate is not a new record claim, a uniform bounded-depth theorem, a Cramér-scale gap estimate, or an all-prime proof.
