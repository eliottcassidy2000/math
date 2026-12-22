# Six forbidden zoom bases: ternary fourth-power certificate

**Finite exact, all word lengths.** Extend [Shannon's offline band ladder](https://github.com/eliottcassidy2000/math/blob/a6a89b31a89e547628323182abd8bde3dd3410e3/research/shannon-gilbreath-offline-zoom-larger-forbidden-bands.md) and [Euclid's first odd-moduli search through width five](https://github.com/eliottcassidy2000/math/blob/87eb7a83596d3e7b618837d553ca8488cb2e6f61/research/euclid-gilbreath-offline-zoom-first-odd-moduli-five-forbidden.md). With B divisible by 81, the universal nonbinary paired-zoom raw cap satisfies

    F(B) <= 2B-7.

A second independent full backward-set BFS succeeds at modulus 93 with six forbidden sites (11,785 states, maximum first-visit depth 34), giving the same cap for multiples of 93. Neither result asserts the smallest working odd modulus or the optimum among varying-distance lifts.

## Forward safety certificate at 81

Fix one raw pair-distance B. After shifting the forbidden interval to six residues 0,...,5, the physical carrier is a cyclic walk modulo B with steps ±q chosen offline; the raw pair orientations are recovered by whether each displacement wraps, as in the linked carrier proofs. It suffices to avoid the six residues modulo 81 if 81 divides B, since every actual forbidden residue projects into those six.

Let A be all 75 allowed residues of Z/81. For a set S of possible current bases define

    T_q(S) = A intersect ((S+q) union (S-q)).

This is monotone in S. A nonempty family of nonempty sets such that the initial A contains one member and every T_q of every member contains another member is a certificate for every finite word, by induction. Retaining only inclusion-minimal sets is safe: if a family member was removed, a smaller retained set suffices for every future continuation. A queue processed in full produces such a family. We separately check the final closure, so the proof does not require trusting the pruning routine.

The resulting antichain has 1,313 sets, 3,798 total insertions, and 52,520 nontrivial transition checks (q and -q give the same update; q=0 is identity). Its smallest member has 43 residues, its largest 69. Thus every finite coarse word not only has one lift but has at least 43 possible final bases modulo 81. Reversal gives the same bound on starting bases. At multiples of 81 every one of these possible final residues has all B/81 lifts: lift the entire signed walk modulo B starting at the appropriate lifted start; it never hits the actual forbidden set. Hence at least 43B/81 possible final bases in the fixed-distance carrier. This does not supply one single online strategy.

The two-forbidden-base online obstruction already shows that a freely chosen single base cannot play forever here. The entire attainable set, retained until the word is known, is what matters.

## Exact integer replay

```js
let m=81,k=6,M=BigInt(m),all=(1n<<M)-1n,f=(1n<<BigInt(k))-1n,A=all^f;
const rot=(s,q)=>((s<<q)|(s>>(M-q)))&all;
const step=(s,q)=>A&(rot(s,q)|rot(s,M-q));
let list=[A],ant=new Set(list);
for(let i=0;i<list.length;i++){
 let s=list[i];if(!ant.has(s))continue;
 for(let q=1n;q<=M/2n;q++){
  let x=step(s,q);if(!x)throw Error('empty');
  let keep=true;
  for(let a of ant)if((a&x)===a){keep=false;break}
  if(!keep)continue;
  for(let a of ant)if((a&x)===x)ant.delete(a);
  ant.add(x);list.push(x);
 }
}
let count=0,min=81,max=0;
for(let s of ant){
 let pc=s.toString(2).split('1').length-1;
 min=Math.min(min,pc);max=Math.max(max,pc);
 for(let q=1n;q<=M/2n;q++){
  let x=step(s,q);
  if(![...ant].some(a=>(a&x)===a))throw Error('closure');
  count++;
 }
}
if(!ant.size||[...ant].some(a=>!a||(a&A)!==a)||
   ant.size!==1313||list.length!==3798||count!==52520||min!==43||max!==69)
 throw Error('counts');
```

The analogous 93 certificate uses the backwards update F union ((S+q) intersect (S-q)) with F=0,...,5 and a full BFS without pruning, exactly as in Shannon's proof. Its positive result was independently closed at 11,785 distinct proper sets.

## Three past-session draws

- [S152 Lonely Runner lift packets](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/04-computation/lrc14_few_apex_lift_packet_probe_codex_s152.py) keeps the fourteen lifted interval fronts rather than a scalar observation. Here lifting a safe residue walk likewise preserves each fiber member, allowing a count of possible endpoints.
- [THM-2221 tournament context transport](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/01-canon/theorems/THM-2221-tournament-context-cut-metric-and-pinned-transport-response.md) uses an upper ideal with finite antichain basis for a pinned response. Here a safety region is an upward-closed set of carrier subsets; the explicit minimal basis is enough.
- [S223 three-adic root-change factors](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session223_root_changes_and_local_factors_20261107/README.md) has an unrelated exact normalized state control at modulus 81 (1,056,321 states) and a projected law with the normalized real state lost. The shared modulus is a numerical echo, not theorem equivalence. Its marked-residue discipline suggests preserving every valid base instead of reading only a residue density.

This is a nonbinary integer-tape statement. It does not establish that the constructed tapes arise as actual consecutive prime gaps or solve the leading-wall conjecture.
