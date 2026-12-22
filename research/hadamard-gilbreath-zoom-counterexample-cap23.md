# Counterexample to F(B)=2B-2: cap 23 works at B=13

The [universal raw-cap conjecture](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md) is false: **F(B)<=2B-3 for every positive multiple of 13**, in particular F(13)<=23. This is an all-length certificate, not a bounded word search. It exploits the difference between the [online midpoint obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/a02d28407297d0ad15cfa24c090a69e997b68882/abstract-concepts/gilbreath-cyclic-zoom-online-midpoint-forbidden-coset.md) and offline feasibility.

Use the [fixed pair distance B carrier](https://github.com/eliottcassidy2000/math/blob/a04dc98802be8a8187c0ed90b7fae1e473e322a5/research/hadamard-gilbreath-nonbinary-zoom-odd-factor-universal-carrier.md). Cap 2B-3 allows lower bases 0..B-3. Translate by 2 in Z/B; the forbidden bases are now residues 0 and 1. The transition is x -> x+q or x-q modulo B, followed by deleting the forbidden vertices. For B=13, keep the whole reachable set of bases, not one online choice.

Here is a six-state inductive certificate. Bit masks encode subsets of Z/13. Each state is nonempty and lies in the initial allowed set. At each coarse step q the image contains another one of the six listed sets; by sign symmetry it suffices to check q=0..6. Every possible word therefore leaves a surviving base. Backtracking a surviving path and lifting each pair orientation gives the literal raw tape within cap 23, finishing an odd-length tape by dropping the last unused entry. A separate unpruned computation finds only 17 reachable subsets, all nonempty.

```js
const B=13, full=(1<<B)-1, H=[1904,3544,5092,6604,7020,7196];
function next(s,q) {
 let t=0;
 for(let x=2;x<B;x++)if(s>>x&1)
  t |= 1<<((x+q)%B) | 1<<((x-q+B)%B);
 return t & (full^3);
}
for(const s of H) {
 if(!s || (s&3))throw Error(s);
 for(let q=0;q<=6;q++) {
  const t=next(s,q);
  if(!H.some(h=>(t&h)===h))throw Error([s,q,t]);
 }
}
const Q=[full^3], seen=new Set(Q);
for(let i=0;i<Q.length;i++)for(let q=0;q<=6;q++){
 const t=next(Q[i],q);
 if(!t)throw Error([i,q]);
 if(!seen.has(t)){seen.add(t);Q.push(t);}
}
if(Q.length!==17)throw Error(Q.length);
```

For 13|B, project the translated walk modulo 13. For a given finite word, choose one complete sign sequence keeping the projected walk away from {0,1} by the preceding certificate. Lift its starting base and use the same signs modulo B. It avoids 0 and 1 there as well, so lifting back to the original raw height range gives F(B)<=2B-3. The construction does not identify the exact cap at B=13 or any larger multiple.

Three archived mechanisms:
- [Offline tournament-comparison heights](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/gilbreath_tournament_boustrophedon_height.md) distinguish the height needed for a prescribed full word from the reserve needed for frozen prefixes.
- [Rule 30 terminal forks](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/riemann_rule30_five_step_terminal_forks_20261211.md) suggest retaining the full suffix set before committing to one continuation.
- [Simplicial carry antichains](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/fermat_f1_simplicial_carry_antichains_conductor_20261210.md) motivate pruning by the order that future transitions preserve, here subset inclusion. This is an integer difference result, not a prime-adjacency claim.

## Five forbidden bases modulo 57

The [wider forbidden-band construction](https://github.com/eliottcassidy2000/math/blob/a6a89b31a89e547628323182abd8bfc79a8baa3/research/shannon-gilbreath-offline-zoom-larger-forbidden-bands.md) also closes with five consecutive forbidden vertices at modulus 57. Thus **F(B)<=2B-6 for every multiple of 57**, including F(57)<=108. These are upper bounds, not exact caps or a minimality claim about the modulus. For cap 2B-h-1, translate the base by h so the consecutive forbidden band is 0..h-1. A certificate modulo a divisor of B avoiding that band lifts to the original modulus.

```js
function bank(B,h){
const b=BigInt(B), all=(1n<<b)-1n, bad=(1n<<BigInt(h))-1n, initial=all^bad;
const safe=new Set([initial]), queue=[initial];
function move(s,k){let q=BigInt(k);return ((s<<q)|(s>>(b-q))|(s<<(b-q))|(s>>q))&initial;}
for(let i=0;i<queue.length;i++){const s=queue[i];if(!safe.has(s))continue;
 for(let q=1;q<=B>>1;q++){const t=move(s,q);if(!t)throw Error([B,h,i,q]);if([...safe].some(u=>(u&t)===u))continue;
  for(const u of safe)if((u&t)===t)safe.delete(u);
  safe.add(t);queue.push(t);
 }}
for(const s of safe)for(let q=0;q<=B>>1;q++){
 const t=move(s,q);if(![...safe].some(u=>(u&t)===u))throw Error("closure");
}
return {visited:queue.length,states:safe.size};
}
const result=bank(57,5);
if(result.visited!==766||result.states!==304)throw Error(JSON.stringify(result));
```