# Exact first-order sieve support for the depth-two seam promotions

[Euler's cap-seven depth-two theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/3372d0f4920e1bb66ff90592d56375b67270259e) bounds the number of shared promoted pins across actual prime cones by O(X/log^6 X). Its first nontrivial scale can be classified exactly: there are **53** five-gap words, each requiring precisely one shared pin in its three-start window. All are all-prime admissible. Consequently any improvement to o(X/log^6 X) in this same public-cap/residue model would run against the Hardy–Littlewood prediction for explicit six-prime patterns.

Use exactly Euler's menu about a depth-two orange cone: expose its precise cap at most seven and all three half-gap residues mod six; privately pin positions that rule out every competing binary-apex tape. Candidate alternative values are v or 8−v as in his checked construction, with the same cap and residue test. Count each cone as its own owner, so a site used by two cones must be promoted once. Let T(X) be the minimum number of promotions for the cones with start prime ≤X in this model. The first finitely many small primes do not affect the assertion.

Let B be the 53 words computed below; for w∈B let N_w(X) count its occurrences as a block of five consecutive half-gaps of actual primes with first prime ≤X. Then, **unconditionally**,

    T(X) = Σ_(w∈B) N_w(X) + O(X/(log X)^7).

Here the sum counts anchored words, not arbitrary placements of the same residues. The exact table is a property of the finite menus, not a prediction that any one word actually occurs infinitely often.

## Why five-gap windows give the entire first-order term

Take overlap components of cones having a nonempty pin requirement. Components of span zero or one in their start indices use no promotions, by the older two-cone calculation. A span-two component lies in a five-gap window; the exhaustive menu test below computes its exact joint promotion number. A word in B has both end cones active, so an occurrence either is exactly one span-two component or is inside a larger component. In the former case it is counted precisely once and pays one.

In every larger component, start at a given member and extend to consecutive members on either side until the span first reaches three. This is possible because the full span is at least three; successive active starts differ by at most two. The resulting span is three or four, and its combined cones cover six or seven consecutive bounded gaps, hence at least seven primes in a bounded window. With bounded multiplicity this charges all large-component cones to a finite set of seven-prime patterns. The fixed-pattern upper-bound sieve used in Euler's original proof gives O(X/log^7 X) such charges (if a pattern is inadmissible it can occur only at bounded starts). Reading all three positions in each charged cone bounds the possible promotion cost. The same count bounds extra B-occurrences inside these components; each has its first cone at the first position, so it is charged only a bounded number of times. The last two possible starts at the cutoff contribute only O(1) bounded-gap cases. Distinct overlap components have disjoint physical sites, so their minima add.

## Exact finite table and positive conditional constant

The following code enumerates all five-gap half-words in {1,…,7}, admissible at 3 and 5 (prime 2 is automatic for even offsets). These are all the wheel tests required for a six-point set, because primes ≥7 cannot be filled by just six offsets. Read the minimal menus in actual time coordinates and price a promoted site once even if all three owners use it.

```js
const h=a=>Math.abs(Math.abs(a[0]-a[1])-Math.abs(a[1]-a[2]));
function good(a,ps) {
  let z=0; const off=[0,...a.map(v=>z+=2*v)];
  return ps.every(p=>new Set(off.map(x=>x%p)).size<p);
}
function menu(a) {
  if(h(a)<2) return [0];
  const H=Math.max(...a),bad=[];
  for(let s=0;s<8;s++){
    const b=a.map((v,i)=>s>>i&1?8-v:v);
    if(b.every((v,i)=>v>=1&&v<=H&&v%6===a[i]%6)&&h(b)<=1&&good(b,[3])) bad.push(s);
  }
  const hits=Array.from({length:8},(_,i)=>i).filter(s=>bad.every(v=>s&v));
  return hits.filter(s=>!hits.some(t=>t!==s&&(s&t)===t));
}
const wt=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const count=[0,0], bad=[];
for(let q=0;q<7**5;q++){
  const a=Array.from({length:5},(_,i)=>1+Math.floor(q/7**i)%7);
  if(!good(a,[3,5])) continue;
  let best=Infinity;
  for(const x of menu(a.slice(0,3)))for(const y0 of menu(a.slice(1,4)))for(const z0 of menu(a.slice(2))){
    const y=y0<<1,z=z0<<2;
    best=Math.min(best,wt((x&y)|(x&z)|(y&z)));
  }
  if(best>1)throw Error(a.join(""));
  count[best]++;
  if(best){
    if(menu(a.slice(0,3)).includes(0)||menu(a.slice(2)).includes(0))throw Error("end cone");
    bad.push(a.join(""));
  }
}
if(count[0]!==2852||count[1]!==53||!bad.includes("12721"))throw Error(count);
```

The word 12721 gives actual offsets (0,2,6,20,24,26). Its two end cones both require the shared middle site: each local menu consists of its two endpoint pins. It has no periodic obstruction. Under the quantitative Hardy–Littlewood prime tuple conjecture for these finitely many six-point constellations, each N_w(X) has leading term its positive singular series times X/log^6 X. Requiring consecutivity does not change that term: a further prime between the prescribed offsets would yield a seven-point pattern of diameter at most 70, whose total count is O(X/log^7 X) by the same sieve. Thus the leading coefficient for T is the sum of those 53 positive singular series. Under merely the existence form of Dickson for 12721 (and a CRT arrangement to exclude the other offsets), infinitely many promotions follow, without a rate.

This matches Euler's upper exponent under the quantitative tuple conjecture. It does not prove the predicted lower bound on actual primes, and does not transfer to a decoding strategy that changes the public data or pools different cones under one owner.
