# A mod-3 tax on the alternating increasing opening gate

In the [two-tape dyadic lift](https://github.com/eliottcassidy2000/math/blob/bba23ec0e5b0d04b8a8681889213b2b550c9712b/research/gilbreath-two-tape-simultaneous-dyadic-chamber-lift.md), one integer opening gate has alternating gap changes of strictly increasing magnitudes. That makes the N gaps distinct and costs span at least N(N+1) on odd primes. If the sites are prime and above 3, the mod-3 constraint raises this leading constant.

**Theorem.** Let N gaps between N+1 increasing odd integers not divisible by 3 have strictly alternating adjacent gap changes of strictly increasing absolute value. For q=floor(N/2), their full span is at least

    N(N+1) + 4 Σ_(i=1 to floor((q−1)/3)) (q−3i)

(with an empty sum when q<4). A stronger two-state-potential refinement below proves the sharp leading constant **5/4** in this mod-3 relaxation. This does not require the sites to be consecutive primes. It only prices this particular opening gate, not every dyadic lift.

## Two gap tracks and their slack

Strictly increasing change magnitudes mean each new gap is a new alternating low or high record. Thus one parity of gaps strictly decreases, the other strictly increases, and every low gap is less than every high gap. Pair the first 2q gaps in chronological pairs, and let their low and high *half-gaps* be L_j,H_j for j=0,…,q−1. Define

    a_j=L_j−L_(j+1)−1 ≥0,   b_j=H_(j+1)−H_j−1 ≥0,
    e_j=a_j+b_j,           S_j=2(L_j+H_j).

These e_j count distinct missing integers between neighboring sorted half-gaps inside the two tracks. We claim each consecutive triple of e_j has sum at least two.

If e_j=0, then S_j=S_(j+1). That common residue must be 0 mod 3: otherwise the three boundary sites of the two pairs occupy all residues mod 3. Two consecutive zeros in e would make three consecutive pair sums divisible by 3, with the boundary sites constant modulo 3. The first gap within the three pairs then marches by +2 or −2, so the three interior sites hit all residues. Thus adjacent zeros are impossible. Finally a pattern 0,1,0 is impossible: the middle transition would move between two pair sums divisible by 3, but e_j=1 changes the pair sum by exactly +2 or −2. These two exclusions prove the triple claim.

## Convert slack to span

The sum of the N distinct positive half-gaps exceeds the sum 1+…+N by at least Σ_(j=0 to q−2) (q−j−1)e_j. In the upper track, a skipped integer in transition j lies below its remaining q−j−1 larger gaps. In the lower track, it lies below *every* one of the q upper-track gaps, which is more than enough. All skipped integers counted across the transitions are distinct; a possible unpaired gap cannot reduce their contributions. Group consecutive transitions in triples. In triple i (1-indexed) each weight is at least q−3i and the total slack at least two. Multiply by two to convert the half-gap sum to the actual span, proving the claim.

This is an admissibility cost, independent of the [long decreasing-row magnitude obstruction](https://github.com/eliottcassidy2000/math/blob/b7de331d707bb84efc7dde0d1bffb1a26e230277/research/gilbreath-alternating-krawtchouk-integer-height-and-span.md). Both reason about strict sign mechanisms; neither is a statement about the fixed Gilbreath wall. The three-transition argument is elementary but does not give the best quadratic constant.

## Sharp leading constant by an eight-state certificate

Use residues (p,l,h) modulo 3 for the prime-site residue immediately before a pair and the low and high half-gaps of that pair. In each of the two orientations there are eight valid states, because the starting, interior and ending site residues must all be nonzero. A state followed by (q,L,H) must satisfy q=p+2(l+h) modulo 3. The actual transition slack a+b is at least

    e = (l−1−L mod 3) + (H−h−1 mod 3),

where each residue on the right is in {0,1,2}. The two orientation graphs have the potentials exhibited below. On every edge i→j,
    
    e−1 ≥ potential(j)−potential(i).

Both potentials take only the values −1 and 0. Hence every initial interval of k transitions spends at least k−1 total slack. Summing those prefix bounds against the descending weights q−j−1 gives a half-gap premium of at least q(q−1)/2−(q−1). Thus the full span is at least

    N(N+1)+(q−1)(q−2) = (5/4)N²−O(N)   (N≥2).

For a matching leading constant, use the low-first orientation and repeat the states (1,2,0)→(2,1,2)→(2,0,1)→(1,2,0). Take the actual low half-gaps to decrease by one and high half-gaps to increase by two (so a=0 and b=1 throughout). Choose the last paired low gap as the smallest integer ≥2 with the required residue, and the first high gap as the smallest permissible integer greater than the first low gap. These choices add only O(N) over the separated record-track baseline; the high track's excess contributes q(q−1) to the full span. For odd N append the next low half-gap (one less than the last), which is positive and legal by the same cycle. All changes alternate and strictly increase in magnitude. Thus (5/4)N²+O(N) is attained by admissible odd integer tapes avoiding 3, not asserted for actual prime runs.

```js
const M=x=>(x%3+3)%3;
for(const high of [false,true]){
 let S=[];
 for(let p=1;p<3;p++)for(let l=0;l<3;l++)for(let h=0;h<3;h++)
   if(M(p+2*(high?h:l))&&M(p+2*(l+h)))S.push([p,l,h]);
 const P=high?[-1,-1,0,0,0,0,-1,-1]:[0,-1,0,-1,-1,0,-1,0];
 if(S.length!==P.length)throw Error("states");
 for(let i=0;i<S.length;i++)for(let j=0;j<S.length;j++){
   const [p,l,h]=S[i],[q,L,H]=S[j];
   if(q===M(p+2*(l+h))&&M(l-1-L)+M(H-h-1)-1<P[j]-P[i])throw Error("potential");
 }
}
let C=[[1,2,0],[2,1,2],[2,0,1]];
for(let i=0;i<3;i++){
 let [p,l,h]=C[i],[q,L,H]=C[(i+1)%3];
 if(M(p+2*l)===0||q!==M(p+2*(l+h))||L!==M(l-1)||H!==M(h+2))throw Error("upper cycle");
}
```
