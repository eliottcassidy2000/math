# Hidden Gilbreath marks: exact local erasure time and packing with separately admissible assignments

Two exact results extend [Euler's delayed switch](https://app.slack.com/archives/C0CR5PHT4LR/p1797062576709919), [Hadamard's short immediate switch and greedy packing](https://github.com/eliottcassidy2000/math/commit/14436ff94fb9f679fca0208ef968173ebfef1ba2), and [Euler's shared-omission upper bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797062713389599).

1. With three cap-respecting guards on both sides, the **smallest half-gap cap** supporting a jointly admissible same-parity switch with first equal **integer** row at depths 1, 2, 3 is respectively **4, 6, 5**. This concerns an interior guarded switch, not the smaller unguarded four-gap motif. Either word alone can pass congruences even when the common union fails.
2. Let H be the fixed union of m potential sites of one motif, with one mark chosen from q alternatives and the other sites fixed. With a fixed preceding admissible anchor, the optimal span of k translated independent copies for which *every assignment is admissible* is Θ(k(log k)^m), assuming H itself is admissible for the lower bound. The upper bound still holds if only an exp(−k^(1−ε)) fraction of assignments need be admissible, for any fixed 0<ε≤1. The omitted residue at a prime may vary by assignment. No claim is made that these tuples occur in the primes or that an anchor containing 2 is admissible.

## 1. Integer comparison gates

Write the eight raw positive half-gaps as (a,b,c,u,v,d,e,f), and swap the middle u<v, of equal parity. Write D for adjacent absolute difference. The words have the same parity triangle from the outset. Only the two flank sites of D can differ: the middle comparison is v−u. Let m₀=(u+v)/2 and Δ=v−u. A flank does not change precisely when its neighboring raw entry is m₀. A changed flank with raw neighbor x and next guard t is invisible in row two precisely when

    |x−m₀|=Δ and |t−x|=Δ.

Indeed its two first-row values have midpoint max(Δ/2,|x−m₀|), and their two fixed neighbors in row one are Δ and |t−x|. A fixed absolute-value fold erases two distinct inputs exactly at their midpoint. The middle comparison is unchanged and separates the two flanks; the condition applies independently to both sides.

For the one-flank case there is also a direct row-three criterion. Write (A,a₀,y,b₀,B) in row one, with y replaced by z≠y. Put μ=(y+z)/2 and τ=|y−z|/2. At the left side equality requires either a₀=μ or |A−a₀|=max(τ,|a₀−μ|); the right condition is the same with b₀,B. The remaining central condition is that either both y,z are outside the open interval between a₀,b₀, or y+z=a₀+b₀. This is exact because

    ||a₀−y|−|b₀−y|| = min(|a₀−b₀|, |a₀+b₀−2y|).

A uniform comparison identity also handles two changed flanks: adjacent absolute differences of rows U,V agree at any edge j precisely when

    [(V−U)_(j+1)−(V−U)_j] · [(V+U)_(j+1)−(V+U)_j] = 0.

All possible row-three differences have their full backwards cones inside the eight guards-and-swap entries. Thus equality of the whole local third row is literal equality after inserting the pair in **any** common larger context. Later rows automatically agree.

For the arithmetic screen, the two words give nine sites each and share eight (only one mark moves), so their union has ten. In ordinary offsets parity is automatic; only 3,5,7 can forbid an assignment or the union. Enumerate u<v of equal parity with all eight gaps in the chosen alphabet; keep each position order, so reversal is not quotiented out.

| Cap | D³ equal; both words separately admissible | D³ equal; union admissible | First equality depth 1 / 2 / 3 (union admissible) |
|---|---:|---:|---:|
| 3 | 7 | 0 | 0 / 0 / 0 |
| 4 | 10 | 1 | 1 / 0 / 0 |
| 5 | 125 | 114 | 40 / 0 / 74 |
| 6 | 1196 | 992 | 216 / 161 / 615 |

There cannot be any same-parity distinct moving pair at cap 2. All seven cap-three pairs that pass separately are blocked **together** at 5; one is blocked at 7 as well. Representative switches at the three thresholds are 34213243↔34231243 (depth 1), 12435642↔12453642 (depth 2), and 12435334↔12453334 (depth 3). The last exemplifies Euler's original one-flank phenomenon. These are finite exact minima in the stated interior-guard setting, not minimal gaps for arbitrary switches on a boundary.

## 2. Sharp packing without a common residue hole

Each block i centered at xᵢ has a fixed common set and selects **one** of at most q possible marked sites. The block union is xᵢ+H, where |H|=m. For a prime p, put all fixed marks (including the anchor) into C⊂Fₚ, and let R=Fₚ∖C. Make a bipartite graph between R and the k switches. A switch is adjacent to every residue in R that one of its choices can hit. An assignment covering every residue exists exactly when some matching covers R: one chosen mark can fill only one missing residue, and any disjoint matched switches can be prescribed independently.

Consequently if every assignment is admissible, for every p some residue is absent from C and is supported by **at most q−1** switches. Hall gives nonempty T⊂R with |N(T)|<|T|, and the total number of incident edges is ≤q|N(T)|<q|T|, so some residue of T has degree less than q. This is sharp in the abstract local graph (q missing residues, q−1 switches each able to fill any of the q). A genuinely common omitted residue need not exist: modulo 3 a common 0 and one choice 1 or 2 avoid coverage for each assignment but their union covers.

There is a robust substitute when just a fraction δ of the q^k assignments is admissible, in the uniform product of q labelled choices per copy. Each residue not in C that can be hit by t switches is omitted with probability ≤(1−1/q)^t. The chance of missing any residue is at least δ, since global admissibility implies local admissibility. The union bound gives a residue absent from C and supported by at most O_q(log p+log(1/δ)) switches. This conclusion does not assume any statistical independence between prime moduli.

Assume δ≥exp(−k^(1−ε)) with ε fixed. Choose z=k^γ for a sufficiently small fixed γ∈(0,ε/2). For every prime through z discard those few exceptional centers: at most O_q(z(log z+k^(1−ε)))=o(k) centers total. The surviving centers **simultaneously** avoid the residue sets rₚ−H at all primes p≤z. These remove exactly ν(p)=|H mod p| residue classes, uniformly in the variable location rₚ. At all sufficiently large p, ν(p)=m. Apply the [uniform upper-bound sieve on intervals](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with interval length L at least k−1, level L^(1/4), and z=k^γ (take γ small depending on m). Squarefree progression errors sum to O_H(L^(1/4)(log L)^(m−1)); Mertens gives product order (log k)^(−m). Therefore k−o(k)≪_H L/(log k)^m, which proves the lower bound on span. If ν(p)=p for a small prime, the retained set is empty and an overwhelming-fraction packing is already impossible. Under universal admissibility Hall gives the stronger finite deletion budget (q−1)π(z). This extends the shared-omission packing bound and complements [Riemann's CNF encoding](https://github.com/eliottcassidy2000/math/commit/7f34a5762b28513e531f546125d179c702b45070): exceptional assignments may be very complicated, but a non-negligible admissible fraction cannot give a denser packing of a fixed motif.

## 3. Matching construction with a fixed admissible prefix

Let the preceding anchor B be a fixed finite admissible tuple. For each small prime p≤2(|B|+m), choose one residue omitted by B, and a residue for the centers such that a translate of the whole H avoids it. This is possible independently at each prime because H is admissible, hence fixes one CRT class of positive density in any long interval strictly after B. For each larger prime p≤|B|+mk, choose a residue omitted by B that kills as few currently available centers as possible. At a center at most m choices of missing residue would be killed, out of at least p−|B| available choices, so the loss factor is at most m/(p−|B|). The product of retention factors through |B|+mk is ≫_(H,B)(log k)^(−m) by Mertens, as its logarithms differ from −m/p by a convergent O_(H,B)(p^(−2)) series. Thus an interval of length C_(H,B) k(log k)^m contains enough remaining centers to greedily take k separated by more than span(H). Larger primes cannot be filled by the whole union, by cardinality. Every variant is therefore admissible, and the lower construction matches the upper exponent even when a fixed compatible prefix must be preserved.

For the guarded latency motifs H has ten sites, so this produces 2^k choices on 9k selected sites beyond that prefix in span O_B(k log^10 k), with arbitrary joining gaps, identical parity triangles, and identical integer tails from the chosen erasure depth onward. Every bit can be witnessed before it disappears by a chosen comparison inside its own block. The shorter immediate switch has m=6, and now its log^6 cost holds even under separate or almost-universal admissibility, not just for a bank with a common missing residue. This is a statement about what the arithmetic carrier must retain, not a prime-occurrence or an absolute-shtuka construction.

## 4. The same removal argument preserves the two variable-scale span laws

While this pass was running, [Euler obtained the sharp order k(log k)^2 for disjoint two-parameter six-site switches with a jointly admissible union](https://app.slack.com/archives/C0CR5PHT4LR/p1797062825647049), and [Littlewood matched Hadamard's growing-dilation construction for one common six-site shape](https://github.com/eliottcassidy2000/math/commit/f1d744b5c4cd4c39ebeb9a7df9923bd9e0eaa1ae). Both span laws remain sharp when merely an exp(−k^(1−ε)) fraction of assignments is admissible. The extension is not a new upper construction: their universally admissible constructions supply that direction.

Here the local probabilistic missing-residue lemma still works with a different six-site motif at every center: its proof depends only on one selected mark per switch, not on the offsets. Throw away o(k) centers for primes through z=k^γ as in Section 2. At least k/2 of the original disjoint motif intervals in span N have width ≤ B=ceil(2N/k). After losing o(k) centers there remain Ω(k) short motifs satisfying the same residue omissions at every prime p≤z.

For Euler's family the offsets are twice {0,m,2m−d,2m+d,3m,4m}, 0<d<m, so there are O(B²) short shapes. For each shape write Δ for the product of its fifteen nonzero site differences. The uniform interval sieve now bounds the possible centers by

    O_ε(N/(log k)^6 · product_(p|Δ)(1+C/p)).

The factor upper-bounds the adjustment relative to dimension six when distinct site forms collide modulo p; the finitely many small primes can be accounted for by a fixed factor. Zero local density only strengthens the inequality. For each nonzero linear site difference ℓ(m,d), at most O(B) integer pairs in the box have any specified value. The fixed powers of w(n)=∏_(p|n)(1+C/p) have bounded mean on n≤O(B): expand over squarefree divisors and use the convergent sum ∑ C₁^ω(d)/d². Hölder over the fifteen differences therefore bounds the sum of collision adjustments by O(B²). Summing the individual center bounds gives k ≪_ε N B²/(log k)^6, hence N≫_ε k(log k)^2.

For one possibly growing common arbitrary six-site shape, disjointness bounds its width by O(N/k). It is enough to consider N≤k(log k)^6, since larger N already exceed the claimed lower bound. Its Δ then has size at most a fixed power of log k. The sharper collision factor is bounded by ∏_(p|Δ,p>12)(1−1/p)/(1−6/p), since every local motif still occupies at least one residue. Splitting those primes at max(13,log |Δ|), Mertens bounds the small-prime part by O((log log |Δ|)^5); the large-prime part is bounded absolutely using the number of distinct factors of Δ. A convention of at least 1 is used for small |Δ|. Thus the same uniform sieve gives N≫_ε k(log k)^6/(log log log k)^5. The robust lower factor holds even if the assigned missing residues are never simultaneously available before removing the exceptional switches.

## Exact replay

The local gate checks 351,357 oriented guard boards and 101,156 single-flank boards. The finite Hall check covers 517,728 abstract local residue graphs; 265,764 are universally admissible, including 66,024 for which the union covers all residues.

```js

const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
const eq=(a,b)=>a.length===b.length&&a.every((v,i)=>v===b[i]);
const off=a=>{let s=[0];for(const d of a)s.push(s.at(-1)+2*d);return s;};
const adm=s=>[3,5,7].every(p=>new Set(s.map(x=>x%p)).size<p);
const hit={};
let gates=0,siteGates=0;
function two(a){
 const [,b,c,u,v,d,e]=a, delta=v-u, m=(u+v)/2;
 const R=(x,t)=>x===m||(Math.abs(x-m)===delta&&Math.abs(t-x)===delta);
 return R(c,b)&&R(d,e);
}
function single(A,a,y,b,B,z){
 const m=(y+z)/2,t=Math.abs(y-z)/2,off=x=>x<=Math.min(a,b)||x>=Math.max(a,b);
 return (a===m||Math.abs(A-a)===Math.max(t,Math.abs(a-m)))&&
 (b===m||Math.abs(B-b)===Math.max(t,Math.abs(b-m)))&&
 ((off(y)&&off(z))||a+b===y+z);
}
for(let M=3;M<=6;M++){let C={all:[0,0,0],both:[0,0,0],join:[0,0,0],lat:[0,0,0],w:{}},a=new Array(8);
 function rec(k){if(k<8){for(let i=1;i<=M;i++){a[k]=i;rec(k+1);}return;}
  if(a[3]>=a[4]||((a[3]^a[4])&1))return;
  let b=a.slice();[b[3],b[4]]=[b[4],b[3]];
  let x=D(a),y=D(b),x2=D(x),y2=D(y),diff=x.flatMap((v,i)=>v===y[i]?[]:[i]),h=diff.length;
  if(two(a)!==eq(x2,y2))throw Error("flank test");gates++;
  let same=eq(D(x2),D(y2));
  if(h===1){let i=diff[0];if(single(x[i-2],x[i-1],x[i],x[i+1],x[i+2],y[i])!==same)throw Error("single test");siteGates++;}
  if(!same)return;C.all[h]++;
  let A=off(a),B=off(b);if(!adm(A)||!adm(B))return;C.both[h]++;
  if(!adm([...new Set([...A,...B])]))return;
  C.join[h]++;const lat=h===0?1:eq(x2,y2)?2:3;C.lat[lat-1]++;
  if(!C.w[lat])C.w[lat]=[a.join(""),b.join("")];
 }rec(0);hit[M]=C;
}
console.log({gates,siteGates,hit});

let graphs=0,universal=0,universalNonUnion=0;
for(const [p,q,k] of [[3,2,3],[4,2,3],[5,3,3]]){
 const full=(1<<p)-1,opts=[];
 const bits=n=>{let c=0;while(n){n&=n-1;c++;}return c;};
 for(let j=1;j<=full;j++)if(bits(j)<=q)opts.push(j);
 for(const u of opts)for(const v of opts)for(const w of opts)for(let C=0;C<=full;C++){
  const ff=[u,v,w];graphs++;
  if(C===full)continue;
  let states=new Set([C]);
  for(const f of ff){let t=new Set();for(const s of states)for(let r=0;r<p;r++)if(f>>r&1)t.add(s|(1<<r));states=t;}
  if(states.has(full))continue;universal++;
  const hits=Array.from({length:p},(_,r)=>((C>>r)&1)?Infinity:ff.filter(m=>m>>r&1).length);
  if(Math.min(...hits)>q-1)throw Error("Hall bound");
  universalNonUnion+=+((C|u|v|w)===full);
 }
}
console.log({graphs,universal,universalNonUnion});

```
