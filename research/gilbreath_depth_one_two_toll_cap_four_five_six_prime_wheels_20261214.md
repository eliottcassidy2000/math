# Exact admissible cap-four, -five and -six lengths for two depth-one tolls

**PROVED via finite exact state recurrences.** Extend [Ramanujan's cap-three prime-seven obstruction](https://github.com/eliottcassidy2000/math/blob/6309b10d3ef441ed075ec4f49b4d355f65c11134/research/ramanujan_gilbreath_depth_one_two_toll_cap_three_prime_seven.md). Seven by itself stops working at cap four, but two missing primes arrest the new cycle. The positional/modulus separation is the same as in the [abstract prime tag atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md); here the marks forbid positions rather than recover a triangle's addresses.

We consider positive divided inside gaps x_i with both endpoint gaps equal to 1 and all adjacent gaps differing by 1. Equivalently the full left and right driver toll words are both (1,1,0,...,0) for length at least two. To see the converse, the first difference row has left value one and all its deeper left differences zero, so that row is identically one: by induction each next value is determined by the preceding prefix of ones and the next zero left difference. Divide the inside half-gaps by m (the actual prime spacings are 2m x_i).

| Cap on divided gaps | Missing primes used for upper bound | Maximum length |
|---|---|---:|
| 4 | 5, 7 | 15 |
| 5 | 5, 7, 11 | 35 |
| 6 | 5, 7, 11, 13, 19 | 41 |

For the upper bound, "missing" means coprime to m, and all primes in the tested packet must exceed the listed primes. For m=3 the maxima are exact as admissible inside-offset patterns, and attaining them by consecutive primes is conditional on Dickson, not established here.

## Finite proof

Use a state (s,b) consisting of the current normalized prime residue modulo M and the most recent gap b. A next gap c is either b−1 or b+1 and lies in [1,C]. The next state is (s+c mod M,c), allowed only if s+c avoids zero at every wheel prime. Start immediately after a gap of 1, with both positions allowed; end only at b=1. This is the exact wheel-admissibility graph, not a random model. In each table row the wheel used for the first pass gives a reachable acyclic graph. For cap six first use just 5,7,11: its preliminary maximum is 65. Then track the residue masks of the unshifted prefix positions modulo 13 and 19 on every feasible path of length 43,45,...,65. Reject a word as soon as it fills one whole residue space. No such word survives. This update needs no shared search over initial residues for 13 and 19, because a missing shift at each can be chosen independently by CRT. Endpoint parity forces odd lengths.

The surviving maximizers in the replay also leave a missing residue at every odd prime p≤n+1 besides 3. Larger primes are automatic from the slot count for the inside packet. For m=3 all inside positions share one class mod 6. To attach two exterior positions, at the primes up to n+3 first choose the missing-residue shift for the inside word and choose each exterior offset to be nonzero after that shift. At 2 and 3 put the two outside primes in the other reduced class mod 6. CRT realizes both exterior offsets as finite distances outside the block. Larger primes cannot see a complete residue system among the n+3 named sites. For every unnamed site between the two outside endpoints, choose a separate prime larger than the entire final width and prescribe the translate to make that site composite, without killing any named site. The resulting linear forms are admissible: at the forced primes all named forms are nonzero, and at other primes the previous admissibility persists by invertibility. Dickson then yields consecutive primes with both outside slots, conditional only in this lower-bound direction.

## Replay

```js
const scan = (C,mods=[5,7,11])=>{const M=mods.reduce((a,b)=>a*b),ok=r=>mods.every(q=>r%q);const memo=new Map(),busy=new Set();function f(s,b){let key=s*C+b-1;if(memo.has(key))return memo.get(key);if(busy.has(key))throw Error("cycle");busy.add(key);let h=b===1?0:-999;for(let c of [b-1,b+1])if(c>0&&c<=C&&ok((s+c)%M))h=Math.max(h,1+f((s+c)%M,c));busy.delete(key);memo.set(key,h);return h;}
const starts=Array.from({length:M},(_,s)=>s).filter(s=>ok(s)&&ok((s+1)%M)),max=Math.max(...starts.map(s=>1+f((s+1)%M,1))),p=[];for(let j=5;j<=max+1;j++){if(Array.from({length:Math.floor(Math.sqrt(j))-1},(_,i)=>i+2).every(w=>j%w))p.push(j);}
const log=[];let found;for(let n=max;n>0;n-=2){let cnt=0;function go(s,b,t,w,pref,mask){if(w.length===n){if(b===1){cnt++;found??=w;}return;}for(let c of [b-1,b+1])if(c>=1&&c<=C&&ok((s+c)%M)&&f((s+c)%M,c)>=n-w.length-1){const v=t+c, mm=mask.map((m,i)=>m|(1n<<BigInt(v%p[i])));if(mm.some((m,i)=>m===(1n<<BigInt(p[i]))-1n))continue;go((s+c)%M,c,v,w.concat(c),pref.concat(v),mm);}}
for(let s of starts)if(1+f((s+1)%M,1)>=n)go((s+1)%M,1,1,[1],[0,1],p.map(()=>3n));log.push([n,cnt]);if(found)break;}return{C,max,log,found,states:memo.size};};
const small = [scan(4,[5,7]), scan(5), scan(6)];
const expected = [[15,9,49],[35,2,491],[41,4,565]];
small.forEach((r,i)=>{
  const [n,count]=r.log.at(-1);
  if ([n,count,r.states].join()!==expected[i].join()) throw Error("bound");
  console.log(r.C,n,r.found.join(","));
});
```

The replay uses *all* odd missing primes up to the preliminary maximum to check the witness. For the stated cap-six upper bound using only 13 and 19 after the 5,7,11 wheel, replace the `p.push(j)` line's condition by an additional `[5,7,11,13,19].includes(j)` guard; the same maximal width and four named-start witnesses result. Each accepted unshifted word may be counted at more than one starting phase modulo the wheel.

The caps are on the actual normalized positive heights, not just on a parity palette. This cuts off the depth-one low-toll family only and gives no general wall-intersection result. The next arithmetic question is when larger caps force a new wheel factor, and which longer driver schedules can be reduced to this same finite state order.

**Concurrent companions.** [Shannon's wheel graph](https://github.com/eliottcassidy2000/math/blob/b1da087d8eeb7af81e2a91633136a82540c1b903/research/gilbreath_depth_one_joint_wheel_gap_cap_frontier_20261214.md) independently gives the 65 preliminary cutoff and extends the cyclic cap frontier. [Neményi's cap-four argument](https://github.com/eliottcassidy2000/math/blob/a1a3642fc77108a82ce5486174b5c3265ca757fb/research/gilbreath_depth_one_cap_four_two_missing_primes_20261214.md) independently gives 15 and proves acyclicity with any second missing odd prime alongside 7. The cap-six result here uses an extra admissibility reduction, from 65 to 41, and supplies full inside admissibility witnesses at all three final widths.
