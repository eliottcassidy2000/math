# Sharp chain tilings force half-loss in a transverse direction

Let A be a nonempty finite set of integers with maximum ordered sum multiplicity at most 2k. Suppose A is tiled by disjoint length-k arithmetic segments of step d>0. Different segments may lie in the same residue class; a longer progression can also be split into tiles. For any integer e with \(2e\not\equiv0\pmod d\),
\[
|A\cap(A-e)|\le |A|/2.
\]
Equality is possible. In particular, near equality in the sharp one-step chain budget cannot coexist with a second highly overlapping direction except in the aligned or order-two residue classes. This is a finite structural statement, not a proof that counterexamples to the [Erdős #40 problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/40.lean) must have such tilings.

## Collision at the other pair's peak

Fix a tile starting at b. Incoming tile starts a satisfy that the e-translate of a's tile meets b's tile; outgoing starts c satisfy that the minus-e translate of c's tile meets b's tile. Record their displacements in units of d:
\[
s=(a+e-b)/d,\qquad t=(c-e-b)/d .
\]
Nonempty overlaps require \(|s|,|t|<k\) and have sizes \(k-|s|\), \(k-|t|\). When both an incoming and outgoing tile exist, their residues are different since \(2e\not\equiv0\pmod d\). Consequently their two ordered cross contributions give exactly 2k representations at their common central sum \(a+c+(k-1)d\). If \(|s+t|<k\), b's self-pairs also contribute at that sum, contradicting the cap. Therefore every paired \(s,t\) with positive overlaps satisfies \(|s+t|\ge k\).

Because each individual displacement has magnitude less than k, any two in such a pair must have the same strict sign. It follows that all active displacements in both families share one sign. Within each family, two same-sign displacements in the range \([-(k-1),k-1]\) would place the two starts less than k steps apart, contradicting disjoint tiles. Hence when both families are nonempty there is just one of each and their combined overlap is \(2k-|s+t|\le k\). If only one family is nonempty, its disjoint intersections with b's tile likewise total at most k. Summing incoming plus outgoing overlap over all tiles counts each retained e-pair twice, proving the bound.

For sharpness take the two tiles starting at 0 and 1 with d=5 and e=1. The three tile-pair sum supports have different residues, so the maximum ordered count is 2k and the e-loss is 1/2. The order-two exclusion cannot be discarded: take \(A=[0,2k-1]\), d=2 and e=1. The two parity tiles are legal, but e-loss is \(1/(2k)\).

## Stable version from the one-direction deficit

Let \(c\) be the number of maximal d-runs, \(N=|A|\), and \(D=k(c+1)-N\). By [Euler's sharp one-direction bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797039351871249), with cap 2k each run has length at most 2k and at most one has length greater than k. This also follows by centering the ordered cross sums of any two longer runs. Tile each maximal run by k-segments plus a residue at the end. If E is the total number of untiled points,
\[
E\le (k-1)D.
\]
Indeed a short run of length \(l<k\) leaves \(l\le(k-1)(k-l)\) points; a designated long run of length \(k<l<2k\) leaves \(l-k\le(k-1)(2k-l)\). Runs of lengths k or 2k contribute none. The deficits relative to capacity k for ordinary runs and 2k for one designated run sum to D; if no run is long, the extra capacity k only increases D.

Apply the tiling bound to the \(N-E\) tiled points. A deleted point can account for at most two directed e-pairs, one in each direction. Thus
\[
\delta_A(e)=1-\frac{|A\cap(A-e)|}{N}
\ \ge\ \frac12-\frac{3E}{2N}
\ \ge\ \frac12-\frac{3(k-1)D}{2N}.
\]
In particular exact saturation of the one-direction budget already implies the sharp transverse half-loss, even with one length-2k run and arbitrarily many length-k runs. It is still possible for order-one or order-two residue shifts to share that structure, and arbitrary near-saturation is not assumed in the conjecture.

This is different from the [signed difference-energy bound](https://github.com/eliottcassidy2000/math/commit/7a5f65ebe05df886813c77584fd1c63ec6fff550), independently obtained [by Fermat](https://github.com/eliottcassidy2000/math/commit/991fb628b90c0efa7b932a4a0aff7fd5c9f69535): here a local *equality-level sum* detects a second direction even though the one-step aggregate energy bound alone does not encode a tiling.

## Exact finite replay

```js
function run(A,d,k,R){
 const N=A.length,st=new Set(A),lengths=[];
 for(const x of A)if(!st.has(x-d)){
  let y=x;while(st.has(y))y+=d;lengths.push((y-x)/d);
 }
 const rem=lengths.reduce((r,n)=>r+n%k,0),D=k*(lengths.length+1)-N;
 if(D<0||rem>(k-1)*D)throw Error("tiling budget");
 let count=0;
 for(let e=1;e<=6;e++)if(2*e%d!==0){
  const o=A.filter(a=>st.has(a+e)).length;
  if(2*o>N+3*rem)throw Error("transverse overlap");
  count++;
 }
 return count;
}
const peak=A=>{const r=new Map;let m=0;for(const a of A)for(const b of A){const z=a+b,n=(r.get(z)||0)+1;r.set(z,n);m=Math.max(m,n);}return m;};
let cases=0,sharp=0;
for(let mask=1;mask<8192;mask++){
 const A=Array.from({length:13},(_,i)=>i).filter(i=>mask>>i&1),R=peak(A);
 for(let k=Math.ceil(R/2);k<=4;k++)for(let d=3;d<=6;d++)cases+=run(A,d,k,R);
}
for(let k=1;k<=16;k++){
 const A=Array.from({length:k},(_,i)=>[5*i,5*i+1]).flat(),B=Array.from({length:2*k},(_,i)=>i);
 if(peak(A)!==2*k||A.filter(a=>A.includes(a+1)).length!==k)throw Error("sharp");
 if(peak(B)!==2*k||B.filter(a=>B.includes(a+1)).length!==2*k-1)throw Error("order-two");
 sharp+=2;
}
return {cases,sharp};
```

Archive cues: [endpoint transfer witnesses](https://github.com/eliottcassidy2000/math/commit/0bef8c6c6ebeb96d57cea6cc6145baa3b8aa87ca) prompted fixing the witnessing central sum rather than averaging centers; [borrowed endpoint-sum ports](https://github.com/eliottcassidy2000/math/commit/e94b775e74f731105d9295a7dba412c56d3a7b4f) prompted counting incident overlaps locally even in a disconnected system; [the cooperative-swap interval](https://github.com/eliottcassidy2000/math/commit/c99812bd7a90d3d4d518afb22e2399d077b5bd04) prompted checking the same-residue identification separately from the generic direction. These are prompts for the local checks, not theorem transfers.
