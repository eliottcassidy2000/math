# Closed formula for the exact-ceiling depth of every prime-gap cap

Write the physical cap as 2(H+1) with integer H≥1, use normalized gaps g/2−1, and let C(H) be the **first depth where height exactly H is forbidden by local prime admissibility**. This does not assert that other heights at that depth are binary. This closes the `(q−1)^2` word search in [Hardy's exact-ceiling proof](https://github.com/eliottcassidy2000/math/blob/70aaf87309d1486178f7e4e0d5490243536593c2/research/hardy_gilbreath_prime_gap_ceiling_exact_modular_obstruction_20261214.md).

For H≡0 or 1 mod 3 the answer is 1 or 2, respectively. For H≡2 mod 3, let q be the smallest odd prime not dividing H+1 (so q≥5). For each odd prime p not dividing H+1, let a_p in {1,…,p−1} be the inverse of H+1 modulo p. Set
```
S_p = p−3           if a_p=1,
      2p−a_p−2      otherwise.
L_q = 2^(1+floor(log₂(q−2)))−1.
C(H) = 1 + min( L_q, min{ S_p : q≤p<2q, p prime, p ∤ H+1 } ).
```
Moreover, **3 and at most one additional odd prime** certify this exact cutoff. The extra prime is not always the first nondivisor: at H=104, q=11 alone with 3 allows the ceiling through depth 15, whereas 13 rules it out starting at depth 11. Sharpness here is for admissible offsets; Dickson gives consecutive-prime attainment conditionally, as in Hardy's proof. The forbidden-depth direction is unconditional on actual prime windows above 2q in the third case, and above 3 in the first two cases.

## Reduce to one exceptional gap

By the exact endpoint lemma, a cap H can survive to an apex only if every input gap is 0 or H in normalized units. One quick proof is by induction: one parent must have value H, forcing its whole subword to be extreme; the other parent has value 0 and shares all but one input. If that last input were strictly interior, taking its successive differences along its rim against inputs already in {0,H} would keep it strictly interior. Thus both parents' input words are extreme. On extreme words the comparison is XOR.

In half-gap units the allowed increments are 1 and H+1. Modulo 3 they are either equal nonzero (no width two), opposite nonzero (mandatory alternation, killed by two differences), or 1 and 0. In the last case at most one 1-step can appear: a second would pass through the third residue. All-hot words have zero apex at positive depth. Thus the only relevant positive-depth word has x hot steps, one 1-step, and y hot steps; its depth is d=x+y. The ceiling persists exactly when x and y share no binary 1 (Lucas).

## Compress every prime veto to a run bound

Translate so that the last value just before the 1-step is zero, then divide by H+1 modulo p. The visited sets are [-x,0] and [a_p,a_p+y] on the p-cycle. If x or y reaches p−1 there is no hole. Otherwise holes of the first interval are the ordinary integers 1,…,p−x−1. When a_p=1, the two intervals concatenate, missing a residue exactly when x+y≤p−3.

For a_p≥2, a hole below a_p exists exactly when the segment from max(1,a_p+y−p+1) to min(a_p−1,p−x−1) is nonempty; this is equivalent to x+y≤2p−a_p−2, since x,y≤p−2. A hole above the second interval requires x+y≤p−a_p−2, a stronger condition. A prime dividing H+1 cannot veto: at most two residues are used. Therefore all individual run bounds combine to x,y≤q−2 and all sum bounds combine by a minimum. Primes at least 2q cannot lower that minimum.

Finally the attainable disjoint-bit sums with each summand at most q−2 are **every** integer from zero to L_q. For d≤q−2 use x=d,y=0. Otherwise put its largest bit in x and the rest in y (and any value beyond L_q has an unavailable bit). This proves the formula. If the winning term is L_q, use just 3 and q. If it is S_p, use just 3 and p: its own disjoint-bit bound L_p is no smaller than L_q. In either case larger depth cannot survive and a shortest full-wheel witness was not lost.

## Scale and examples

By the prime number theorem, log(H+1) is at least the sum of log p over odd p<q, so C(H)≤(2+o(1))log H. An order-log lower sequence is explicit: for any growing odd prime q, make H+1 a multiple of the odd primorial below q, with inverse 2 mod q. Choose the smallest positive multiplier in the desired class modulo q. The word consisting of a 1-step and q−2 hot steps is admissible and reaches height H at depth q−2, with log(H+1)=(1+o(1))q. Thus the logarithmic scale is sharp in the admissible model, not a claimed exact asymptotic coefficient or unconditional prime realization.

| Normalized cap H | Physical cap | Last admissible ceiling depth |
|---:|---:|---:|
| 4 | 10 | 1 |
| 5 | 12 | 2 |
| 14 | 30 | 4 |
| 29 | 60 | 7 |
| 104 | 210 | 10 |

At H=29, five hot steps on one side and two on the other give a sharp witness. At H=104, the witness has run lengths 2 and 8. These are admissible words; the proof does not say that every smaller ceiling occurs among actual primes.

## Replay

The following compares the closed formula with literal apex and residue calculations over the endpoint words at caps H=1,…,300. 
```js

const small=Array.from({length:200},(_,k)=>k+2).filter(x=>{for(let p=2;p*p<=x;p++)if(x%p===0)return false;return true;});
function formula(H){
 if(H%3===0)return [1];
 if(H%3===1)return [2];
 const q=small.find(p=>p>=5&&(H+1)%p),terms=[];
 for(const p of small)if(p>=5&&p<2*q&&(H+1)%p){
   let a=1;while(a*(H+1)%p!==1)a++;
   terms.push([p,a,a===1?p-3:2*p-a-2]);
 }
 const cliff=2**(1+Math.floor(Math.log2(q-2)))-1;
 return [1+Math.min(cliff,...terms.map(t=>t[2])),q,cliff,terms.sort((a,b)=>a[2]-b[2])[0]];
}
let count=0,res=[];
for(let H=1;H<=300;H++){
 const [D,q]=formula(H);let peak=0;
 const h=q?2*q:5;
 for(let x=0;x<h;x++)for(let y=0;y<h;y++){
  const w=[...Array(x).fill(H),0,...Array(y).fill(H)],S=[0];
  for(const z of w)S.push(S.at(-1)+1+z);
  if(small.some(p=>p>2&&p<=S.length&&new Set(S.map(x=>x%p)).size===p))continue;
  let t=w;while(t.length>1)t=t.slice(1).map((x,k)=>Math.abs(x-t[k]));
  if(t[0]===H)peak=Math.max(peak,w.length-1);count++;
 }
 if(peak+1!==D)throw Error([H,peak,D]);if(H<41)res.push([H,D,q]);
}
console.log({count,res});

```
