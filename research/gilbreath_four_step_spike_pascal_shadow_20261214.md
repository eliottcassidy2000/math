# Four-step cancellation sharpens the Pascal shadow of a large gap

[Hadamard's two-step shadow](https://github.com/eliottcassidy2000/math/blob/c00a18218de906f5bfcda0e176b87c9786f52303/research/gilbreath_single_spike_two_step_pascal_shadow_20261214.md) tracks an isolated spike through depth d when its contrast is of order sqrt(2)^d. The four-row grouping lowers the sufficient base to ((3+sqrt(17))/2)^(1/4) < 1.374, for arbitrary nonnegative backgrounds. This is a finite-tape theorem; it does not place an isolated spike on the required prime-wall route.

Suppose at a block start that high cells are in a single phase mod 4, have heights in [U−L,U], and all other cells are ≤B. Assume U>2(L+4B). Then at depth four the new high mask is obtained by four XOR updates, remains in the same phase mod 4, and the new loss and low-height budgets are
```
(L,B) ↦ (L+4B,L+2B).
```
For depths 1, 2, 3 each input cone contains at most one original high. Without a high it is bounded by B; with one, use its true height as the cap. The two-step lemma starting with zero loss gives loss at most 2B through row two and low values ≤B, hence through row three loss ≤3B and the XOR mask. Thus the intermediate components are separated by U/2.

A depth-four cone uses five starting cells. With zero highs it is bounded by B. With one high, Hadamard's two-step bound used twice starting with zero loss gives high loss at most 4B or low height at most 2B, relative to its own cap. With two highs, they are precisely the endpoints; write the cone (A,a,b,c,C). After two steps its boundary cells are A−a−|a−b| and C−c−|b−c|. On the third row both subtract the same middle cell. Hence the apex is
```
|A − C − 2((a−b)_+ − (c−b)_+)| ≤ L+2B.
```
This bound is sharp as a local comparison: take b=c=0, a=B, A=U−L, C=U. Local sharpness is not a claim that one long single-spike trajectory simultaneously attains all bounds. The four-step high mask remains on its phase because (1+S)^4=1+S^4 in characteristic two.

For one initial spike start at (L,B)=(0,M). The matrix [[1,4],[1,2]] has Perron eigenvalue (3+sqrt(17))/2; take t=ceil(d/4) and U>2L_t, which suffices for all t blocks and for the last partial block by padding outside the tape if needed. This proves the smaller exponential base. A unit-per-depth loss envelope already fails with binary background: at depth 12, position 4 and the background mask 3088 (compressed by deleting the spike slot) yield loss 13, checked below. A larger constant times depth is not excluded.

Archive draws: [global support in quartic reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguishes the global XOR mask from its local read; [square-sum reflection ports](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) preserve both boundary roles on a common phase; [triangle-book overlap](https://github.com/eliottcassidy2000/math/commit/dab525de4d3f8ecc5c18f2781279fa6858de49b9) suggests subtracting the shared toll before bounding the two sides.

## Improvement to a sixteen-row block: base 44^(1/16)

[Euclid's eight-row block rule](https://github.com/eliottcassidy2000/math/blob/da9b99eaf4239d6be1aaf5862c3210d099798452/research/gilbreath_eight_row_pascal_spike_envelope_20261214.md) bounds the low output from one interior spike after eight rows by 8B. The key estimates can be improved to b_8≤6 and b_16≤44 for an initial isolated spike and other inputs at most B, where b_R bounds the low output in units of B. Take the spike sufficiently high to keep the bands separated through each local derivation, for example above 2^19 B. For an arbitrary aligned R-block, Euclid's rule then gives low bound max(b_R B,L+(R−2)B) and high loss L+RB.

For b_8, if the marked spike is not centered at position 4, after four rows at most one high lies in the five remaining sites. The next four rows then give low output ≤4B (initial low cap at that stage ≤2B). If it is centered, those five sites have two highs at the endpoints. In the **middle three** low sites, the outer two have height at most B, not 2B. Indeed at row two the two high cells straddle a common low S formed by the difference of the first two left/right charges; S≤B. Their outside low neighbors x,y are ≤B as well, since the respective cones exclude the spike. Row three branches from each high. In row four the first two adjacent branches from the left high pay x and S, so their difference is |x−S|≤B. The analogous right difference is |y−S|≤B. The middle site between them is nonnegative, which is all we need. In the explicit depth-four apex formula applied to this row-four tape, a,c≤B so the two positive parts differ by at most B even though its middle b could be 2B. The row-four endpoint losses are at most 4B, hence the final low height is at most 6B.

For b_16, after eight rows the lows are at most 6B and the high losses at most 8B (high outputs are just the extreme boundary descendants). If only one high remains in the nine-site input for the second eight rows, the low output is ≤6·6B. If two remain, they are endpoints and Euclid's rule gives ≤8B+6·6B=44B. If none remains, the bound is immediate from the low cap. This proves b_16≤44.

For the global dynamics at aligned depth 16k choose B_k=44^k M and L_k=(16/43)(44^k−1)M. The next aligned high loss is at most L_k+16B_k=L_(k+1); the low bound max(44B_k,L_k+14B_k) is 44B_k. Within each block the informal requirement “sufficiently high” is certified by tracking the actual row against the ideal binary row scaled by U: each absolute-difference step multiplies the sup error by at most two. Since L_k≤B_k, the sup error stays ≤2^16 B_k throughout the block. Take U>2^20 M·44^floor(d/16), which also makes each temporary local spike tall enough for the derivations of b_8 and b_16. Then the indicator really is the ideal Pascal mask through depth d. In particular the exponential base drops from 8^(1/8)≈1.297 to **44^(1/16)<1.267**. This is a sufficient envelope, not an optimality claim.

## Replay (149,244 checked cells)
```js
function run(){
 let state=1729,rand=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)>>>8)%n,checks=0;
 for(let j=0;j<2400;j++){
  const L=rand(121),B=1+rand(70),U=2*(L+4*B)+1,c=rand(4),len=6+rand(25);
  let b=Array.from({length:len},(_,i)=>+(i%4===c&&rand(3)>0));
  let a=b.map(v=>v?U-rand(L+1):rand(B+1));
  for(let k=1;k<=4;k++){
   a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));b=b.slice(1).map((v,i)=>v^b[i]);
   for(let i=0;i<a.length;i++){
    if((a[i]>U/2)!==Boolean(b[i]))throw Error("support");
    if(k===4&&(b[i]?U-a[i]>L+4*B:a[i]>L+2*B))throw Error("bound");
    checks++;
   }
  }
 }
 const u=100000,m=3088,pos=4;
 let a=Array.from({length:13},(_,i)=>i===pos?u:(m>>(i-(i>pos)))&1);
 while(a.length>1)a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
 if(a[0]!==u-13)throw Error("linear witness");
 return checks;
}
console.log(run());
```
