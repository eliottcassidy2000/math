# A fixed overlap gives first meetings after arbitrarily long Collatz ascents

Use the signed shortcut maps T_ε(x)=x/2 for even x and (3x+ε)/2 for odd x, with ε=±1 and positive x. A bit is the **input parity** of a shortcut. For every L≥16 there is an explicit infinite arithmetic family on **each** sign rail with the following properties:

* Both seeds go through L copies of 110. The larger then reaches its **first** run of three consecutive odd inputs, with neither a literal retreat nor a contracting coefficient before the triple.
* The two arms first meet after 3L+9 and 3L+8 shortcuts, respectively. The larger arm has still **never been below its original seed** at that meeting.
* The smaller seed is exactly (n−5ε)/2. The common future is a certificate for a least-counterexample argument, or for a standalone proof when the smaller seed's own certificate is attached.

This is not a uniform coverage claim. It complements the [bounded bidirectional compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md), the [fixed-count order-n receipt](https://github.com/eliottcassidy2000/math/blob/188128775dca1c7e3ca33f3c23a407429099a98e/05-knowledge/results/collatz_triangle_receipt_tapes_20261209/README.md), and the public later-join examples [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797430537066909), [Weil](https://app.slack.com/archives/C0CR5PHT4LR/p1797430537411849), and [Riemann](https://app.slack.com/archives/C0CR5PHT4LR/p1797430570469429) shared in the seminar. Those use other exit conditions; here both long ascents have no triple until the large arm's exit, and the explicit first meeting is still above the larger source.

## The two tails agree at the fast-pair fixed point, not just modulo a table

Write R=T_ε^(110) for the formal three-shortcut word (9x+5ε)/8. Its distinguished center c=−5ε is fixed. Define the formal words

    F=111010000 : (81x+73ε)/512,
    G=10101001  : (81x+239ε)/256.

They agree at c, where the value is −83ε/128, even though their slopes differ by two. Consequently F=G∘φ identically, where φ(x)=c+(x−c)/2. The map φ commutes with R because they are centered at the same c. This is the common-future identity F∘R^L=G∘R^L∘φ, but only the following exact guards turn it into actual paths.

Choose u≥8192 with 9^L u≡396ε (mod 512) and put

    n=8^L u−5ε,      m=8^L u/2−5ε.

This single class always exists; its v₂(u) is exactly two. Both n and m follow L legal copies of 110: at the start of each block the offset from c is a multiple of eight, giving odd–odd–even, and at the two ends of the full ascent the offsets 9^Lu and 9^Lu/2 are still even. At the first exit the primary endpoint is x=c+9^L u. Its F numerator is 81·9^L u−332ε; the stated congruence makes it divisible by 512. Final dyadic integrality forces all earlier parities of that formal word (each prefix denominator divides the final denominator and all suffix numerators multiplying the prefix numerator there are odd). The second arm at the exit is φ(x), a positive integer, and its G endpoint is the same integer by identity; therefore the same terminal-divisibility argument makes its G word legal too. The tails require no choice of a different lift after the exits.

The replay below also proves a small minimality statement: among half-offset pairs of this type with a primary word beginning 111, the earliest possible F length is nine. In this model the common-center equality and slope ratio force G to have one fewer bit and the same odd count. Comparing the two integer carries is then an exhaustive finite test. This is not shortest among arbitrary later-join constructions.

## Exact first hit and first meeting

On either arm mark the negative-center shadow of every formal word (the negative of the plus list on the minus rail). In the fast pairs the shadows repeat −5,−7,−10 on the plus rail. The two tail lists, including the common entry shadow −5, are

    F: −5, −7, −10, −29/2, −29/4, −83/8, −83/16, −83/32, −83/64, −83/128
    G: −5, −7, −7/2, −19/4, −19/8, −49/16, −49/32, −49/64, −83/128.

Each visited value is a shadow plus a rational coefficient times u. All those coefficients lie in (1/512)Z (during block i use 8^(L−i)9^i times u, dividing at most by 4 inside a block and by an additional 2 on the small arm). Shadows have pairwise difference of magnitude less than 15. Since u≥8192, two values with different coefficients cannot coincide. Equal shadows in the preperiod occur only when the phase within a 110 block is the same, considering the initial matching phases of the two tails as continued blocks. In that case the coefficients cannot coincide: their ratio is 2 times an integer power of 9/8. The sole remaining common shadow is the final −83ε/128, where coefficients agree. This proves **first** meeting, including comparisons of different time indices.

The primary start has coefficient 8^L on u; each nonempty prefix in the 110 ascent has strictly larger coefficient and cannot fall below its start. In the F tail the least relative slope is its final slope 81/512. For L≥16, 81·9^L>512·8^L, so every primary tail coefficient is also strictly above 8^L. The same integer-grid bound, including the signs of the shadow errors, proves actual heights strictly above n. Thus no initial retreat can be forced before the triple. The double odd pattern 110 has no run of three; the triple starts precisely on entering F. A different sort of frontier, such as the first entry into a halving band, needs its own strict inequality against the original n. This is the analogy with the [Gilbreath Young boundary and its marked comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md), not a transfer of prime-gap dynamics.

## A ladder of arbitrarily smaller mates

Demand in addition that u=9^J w with w≥8192 and 9^(L+J)w≡396ε mod 512. This is always possible by the independent odd and dyadic clocks. For j=0,…,J set

    m_j = 8^(L+j) 9^(J−j) w /2 −5ε.

Each m_j executes L+j copies of 110 and lands on the *same* input φ(R^L(n)) of G. These are distinct decreasing positive sources. Their largest to smallest offsets relative to n are exactly (m_j+5ε)/(n+5ε)=(8/9)^j/2. Therefore the certifying smaller seed can be arbitrarily small as a fraction of n, with the shared terminal y still above n for all L≥16. For each m_j the intersection with the marked n-route is still first at y: use w instead of u in the coefficient grid (all coefficients remain in (1/512)Z) and on same-phase fast pairs the coefficient ratio remains 2 times a power of 9/8. The shorter sources do merge with one another on the alternate rail before joining the marked route. This is a backward ladder on the ternary packet tree, not a uniform bound on the absolute size of the eventual smaller seed.

A separate constraint on this splice architecture eliminates larger *pure dyadic* scale separations: if F begins 111 and F(c)=G(c), the negative-center word F first violates parity at index 2. A first violation produces a half-odd rational, and each further shortcut doubles its reduced denominator. Thus the reduced denominator at F(c) is 2^(|F|−2); if the slope ratio is 2^(−k), then |F|−|G|=k and both words have the same odd count, so G must first violate parity at index 2−k. Necessarily k≤2. This is why the unbounded smaller-source ladder uses the additional odd prime rather than repeatedly claiming a new pure half-offset splice.

## The signed multiplication-table graph and its actual shared cells

Use one vertex for each signed integer z, with one raw outgoing arc following z→z/2 for even z and z→3z+1 for odd z. Label this arc by the unique multiplication-table size |4z+1|. This is a bijection onto all positive odd sizes, including the zero table mod 1 at z=0. Positive z=n uses size 4n+1; negative z=−n uses 4n−1 and its magnitude follows 3n−1. The minus arc addresses 3,7,11,15 therefore give 1→2, 2→1, 3→8, 4→2 as requested. The positive raw 1→4→2→1 cycle has table sizes 5,17,9 in this convention. In the **complementary address** |4z−1| its sizes are 3,15,7. These are two coordinates on the same graph, not two orders simultaneously assigned to distinct arcs. Asking for size 3,7,15 in both rails as literal primary labels would reuse sizes. The trivial positive cycle is displayed, not asserted to be the only possible cycle.

The central two-by-two cells of the primary table recover the two complementary entries n and 3n+ε, as in the [signed middle-square dictionary](../05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md). The adjacent complementary table of size m' = m±2 also has an exact larger common cell chart: for positive row and column indices a,b below min(m,m'), the two least-residue cells are equal **iff ab<min(m,m')**. Proof: equality gives a shared representative r with ab−r divisible by lcm(m,m'). Adjacent odd sizes are coprime and ab<mm', so ab=r. The converse is immediate. This exact shared chart is the Ferrers diagram with row lengths floor((min(m,m')−1)/a). Beyond the boundary the common address stays available, but it needs the actual integer product or the named wrap quotient rather than directly copying the residue. For arbitrary two tables their algebraic common quotient is mod gcd; the Ferrers equality above is a more informative statement about actual cells of the adjacent paired tables.

The long joins are two incoming paths to one same signed vertex of this graph; they do not break outdegree one or require a tournament.

## Exact finite replay

The identities prove the infinite statements. The code checks each sign through thirty-two fast-pair blocks, computes explicit witnesses with L=16, and verifies minimality within the half-offset tail search through length nine.

```js

const assert=x=>{if(!x)throw Error("check");};
const tr=(x,s)=>x%2n===0n?x/2n:(3n*x+s)/2n;
const f="111010000",g="10101001";
const play=(x,w,s)=>{const o=[x];for(let p of w){assert(Number(x%2n)===Number(p));x=tr(x,s);o.push(x);}return o};
function recipe(L,s){
 let p=9n**BigInt(L),u=8192n;while((p*u-396n*s)%512n!==0n)u++;
 const n=8n**BigInt(L)*u-5n*s,m=(n-5n*s)/2n;
 assert(m>0n&&m<n);
 const a=play(n,"110".repeat(L)+f,s),b=play(m,"110".repeat(L)+g,s);
 assert(a.at(-1)===b.at(-1));
 assert(a.slice(0,3*L+1).every(x=>x>=n));
 if(L>=16)assert(a.every(x=>x>=n));
 const S=new Set(b.slice(0,-1));assert(a.every(x=>!S.has(x)));
 assert(!a.slice(0,-1).includes(b.at(-1)));
 return [L,String(s),String(u),String(n),String(m),String(a.at(-1))];
}
for(let L=0;L<=32;L++)for(const s of [1n,-1n])recipe(L,s);
const examples=[recipe(16,1n),recipe(16,-1n)];
let W=[[1,0,""]], prior;
for(let t=1;t<=9;t++){
 prior=W;W=[];
 for(const [A,B,w] of prior) W.push([A,B,w+"0"],[3*A,3*B+2**(t-1),w+"1"]);
 const tab=new Map(prior.map(([A,B,w])=>[`${A}/${B}`,w]));
 let hits=[];
 for(const [A,B,w] of W) if(w.startsWith("111")&&(B+5*A)%2===0){
  const v=tab.get(`${A}/${(B+5*A)/2}`);
  if(v!==undefined)hits.push([w,v]);
 }
 if(t<9)assert(hits.length===0);
 if(t===9)assert(hits.some(([w,v])=>w===f&&v===g));
}
console.log(examples);
```
