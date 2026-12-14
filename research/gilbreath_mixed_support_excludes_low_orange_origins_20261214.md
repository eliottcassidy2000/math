# Mixed prime-gap parity screens the lowest orange sources at the fixed wall

**Unconditional on the actual consecutive primes:** no orange cell at the half-gap wall starting at prime 3 can have a top source smaller than 5. The proof uses two genuinely different colors, parity from Rule 90 and one local prohibition modulo 3; it neither asserts that a height-5 source is impossible at the wall nor proves Gilbreath. This extends [Euler’s rise budget](https://github.com/eliottcassidy2000/abstract-structures/blob/d326a42a28101cfa687ecb8b177b8125ced825f2/cards/marked-ray-escape/gilbreath-boundary-residue-rise-budget.md) and Parmenides’s first-hop observation in the same discussion.

Let g_i=(p_(i+1)−p_i)/2 with p_0=3. A cell is orange if its integer height exceeds 1. “Wall” means column zero in this normalized half-gap array; a hot value there is exactly the obstruction to continuing the original leading red column at 1. An orange cell's actual source and path are obtained by following the strictly larger parent backward. Forward along this named path, the exact toll at each step is the skipped sibling height. At the first step that sibling is another positive top gap.

## 1. A whole-support parity test

Suppose the first two top gaps of the growing support have the same parity e, and all subsequent skipped siblings are even. Then **all** top gaps in the final support have parity e. Induct on the interval size. The parity of a skipped sibling at positive depth r is the XOR/Pascal form supported on that sibling’s interval. The newly adjoined endpoint occurs with coefficient one. If all the earlier top bits are e, putting e at the endpoint gives a constant top word on the sibling and hence even XOR at every positive depth. There is exactly one value for the unknown endpoint, so it must be e. This uses the endpoint coefficient, not an inference that a named source is a nonzero summand of the apex formula.

There is a second elementary constraint on actual primes. Two consecutive half-gaps congruent to the *same nonzero residue* modulo 3 are forbidden when the three primes exceed 3: twice that residue describes a three-term full orbit modulo 3. The only initial exception involving prime 3 is known explicitly, the first pair (1,1).

## 2. Exclusion of heights 2, 3 and 4

- **Source 2.** Every genuine first toll is positive, so it cannot remain orange even one step.
- **Source 3.** The first toll has to be 1. The two gaps are then odd; all later charges are zero because the residual is already 2. The entire support must have odd half-gaps.
- **Source 4.** The first toll has to be 1 or 2. The adjacent pair (4,1) or (1,4) is forbidden modulo 3, including the anchored initial triple, which is (3,5,7). Thus the first toll is 2; all later charges are zero. The entire support must have even half-gaps.

Consequently a cell with a **mixed-parity supporting interval** cannot have an orange source of height at most 4. Every wall support of depth at least 2 contains the mixed prefix (1,1,2). The first two wall cells themselves have heights 1 and 0. Hence the stated wall exclusion holds at **all** depths. This depends on a fixed anchor: [Weil's square tail](https://github.com/eliottcassidy2000/math/blob/c7f94757721ca6c9eab182649994db79dc93187d/research/weil_gilbreath_admissible_persistent_low_orange_square_tail_20261214.md) exhibits arbitrarily deep local admissible all-odd supports with a height-3 source, and an actual finite arm. No statement of uniform death of low origins throughout the tape is intended.

## 3. Exact next gate: the first two charges from a height-5 source

If a height-5 source reaches an orange cell with mixed support, its first two tolls are **both 1**. At the first step 2 is forbidden beside 5 modulo 3; 3 leaves height 2 with an odd/odd bottom pair and all later skips zero. Thus the first toll must be 1. The resulting pair (5,1), possibly reversed, cannot have a zero second toll: the new gap would have to duplicate the adjoining endpoint, yielding an adjacent (5,5) or (1,1), respectively. Neither is possible in this block (the sole initial (1,1) is followed by 2). A second toll 2 would finish the entire allowable loss with every positive-depth skip even, and the support would stay all odd. So the second toll is 1. In the orientation where the first pair is (5,1), the only three local words after two steps are
```
(5,1,2), (4,5,1), (6,5,1).
```
They come from the equations |x−1|=1 or |x−5|=1 and positivity. Reflections give the other orientation. The residual is 3: at most one further toll of 1 is allowed anywhere, and all the other skips must be zero. A prospective mixed-support height-5 route can therefore be split by its two immediate marked folds and by the position of a possible third unit toll, not by free, independently chosen even labels.

This gate does not kill the tier off the wall. The actual consecutive-prime block from 128,941 to 129,089 has half-gaps
```
(5,4,5,1,5,1,2,3,4,5,6,7,6,6,11,3).
```
Its unique depth-15 orange source is the 5 starting at 128,971, and its three unit charges occur at steps 1, 2 and 12 inclusive; all other charges are zero. Its apex is 2. The mixed case is therefore real, not just an artifact of a parity relaxation. The finite scan through 999,983 finds no deeper mixed source-5 arm in that interval; this maximum is not claimed universally.

## 3a. The height-5 even-wall candidate is a single two-bit relay

[Gauss's row gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) and [Shannon's coverage test](https://github.com/eliottcassidy2000/math/blob/a478293dbbd1c48ce5a2eded15a15adc7e6cdd8e/research/gilbreath_small_origins_mod_three_and_last_charge_blackout_20261214.md) additionally force the third positive toll on the anchored wall: row two starts with 1, so its gcd is one and an orange arrival after row two cannot spend zero thereafter. Thus the apex would be **exactly 2**, and the third toll is at the last row r with any odd cell in the finite cone. If a cone is all even from the start, it cannot contain the marked starter anyway.

There is at most **one** candidate source once the last odd row is labeled modulo four. This is a relay between two binary evolutions, not just a count of permissible paths:

1. Row r is entirely odd, since the following row is entirely even. Compute row r+1 modulo four from row r without any comparison: for two odd parents, x−y is even, so it equals y−x modulo four. Every later row is even, so the same observation applies.
2. Divide the even rows by two. A prospective apex 2 has an odd quotient. Starting from that apex, follow its unique odd-parent Rule 90 route back to row r+1. This selects a single transition site. If the quotient apex bit is zero there is no candidate.
3. At the transition site, the candidate larger parent must be height 3 and the sibling height 1. Its odd parents necessarily have distinct residues modulo four (the difference is 2), so choose the parent with residue 3. Now follow the unique odd-parent path in the original parity triangle back to row two. The height-5 route, if it exists, must use the matching starter at that one selected row-two cell.

If the odd route at a positive depth is given, its parity-preserving continuation is unique because an odd XOR has exactly one odd parent. Actual zero tolls are stronger than this parity condition: the relay identifies the address to test, not whether the positive even expenses vanish. On the actual mixed interior witness above, r=11 (depth zero at the top) and the relay recovers row-two support starting at index 4 of the displayed word, namely (5,1,2). This last-odd-row relay is unrestricted as an address test for the height-5 profile, independent of how far the last black bit lies from the apex.

## 3b. Actual three-prime blocks force a sublinear last-odd depth

This is the arithmetic restriction on the relay, distinct from Shannon's fixed anchored-prefix cutoff. Immediately before the final charge, restrict to the chosen height-3 cone, whose apex is at depth r (the last row with an odd entry for the full wall cone). From row two onward it has paid only zeros. The [row-gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md) therefore forces every row-two cell in this subcone to be divisible by 3. Thus all of its row-one entries, the absolute differences of adjacent half-gaps, are congruent modulo 3. At each of the three admissible starter triples the consecutive row-one entries are 1 and 4, or 4 and 1. **The common class is 1, not 0.**

In particular this interval of top gaps cannot contain two adjacent half-gaps both divisible by 3: their row-one difference would also be a multiple of 3. Equivalently its prime block cannot contain three successive primes all in the same reduced mod-3 class. This condition is an obstruction anywhere in the proposed height-3 support, not just a test at one fixed left coordinate. The exhibited mixed interior survivor passes it up to its forced transition.

Fix any δ>0 with a=7/12+δ<1. The previously proved [short-interval actual-prime cluster theorem](https://github.com/eliottcassidy2000/math/blob/72d3221de2a465545ffae92e95731591fd29508e/research/gilbreath_two_hot_boundaries_actual_primes_every_short_interval_20261214.md) applied with modulus 3 and a cluster of at least three primes shows that every sufficiently large interval [Y,Y+Y^a] contains such a triple of actual consecutive primes. The extra exterior-gap conclusion of that theorem is not needed. Consequently any proposed height-3 subcone with last prime ≤X has physical span O_δ(X^a). To see uniformity when the left endpoint is small, start the short interval at the larger of the left endpoint and the fixed threshold from the cluster theorem; the lost length is bounded independently of X. For all starts above threshold, the short-interval length is at most X^a. Since consecutive odd primes are spaced at least two apart, the number r+1 of top half-gaps in the subcone is O_δ(X^a).

Hence, **if a height-5 origin causes an orange wall cell at endpoint X, the last odd row r lies at O_δ(X^(7/12+δ)), whereas the total wall depth is asymptotic to X/log X.** The remaining case is a white tail comprising all but a sublinear initial segment, not merely a fixed window of white. This imposes the same bound on a dyadic period of the full half-gap parity prefix: row r+1 vanishes mod 2; multiply its difference operator by the missing power of 1+shift to reach a power of two P with r+1≤P<2(r+1), so the half-gap bits agree at separation P wherever both sites are in that prefix. The prime mod-4 labels then agree at separation 2P. No theorem excluding all such growing dyadic periods is asserted here. This deduction uses actual consecutive-prime clusters and does not apply to an arbitrary prime-admissible ramp.

## 4. Quadratic reciprocity and the marked cut

Write b_i=(p_i−1)/2 mod2. The top half-gap parity is b_i+b_(i+1). On a finite index set the sign of an interval-parity cut from i to j is (−1)^(b_i+b_j), precisely the switch of an oriented edge across the cut labeled by b. Such cuts forget a global complement. Quadratic reciprocity for the prime pair reads (−1)^(b_i b_j), which is not itself the switch sign. With the anchor b_0=1, read c_i=b_i+b_0 from the interval cut, then b_i b_j=(c_i+b_0)(c_j+b_0). Thus the cut **plus the anchored bit** recovers the reciprocity sign, without claiming it recovers either individual Legendre symbol or the integer skipped charges. In particular, with only the switch data the two constant phase assignments look identical as cuts but give opposite reciprocity signs on every off-diagonal pair. The fixed bit here is arithmetic, supplied by the starting prime 3.

## Historical transfers and exact replay

- [March’s missing-edge path-homology census](https://github.com/eliottcassidy2000/math/blob/19088de80f70bbaefec6966e5b9f2108ee32a229/04-computation/beta2_missing_edge_mechanism.py) asks what one missing incidence conceals. Here the unobserved newly attached endpoint is instead uniquely forced by a named zero sibling.
- [July’s clamped-grid theorem](https://github.com/eliottcassidy2000/math/blob/a56b4584abf06d28cf1f9f8fe1723b1ab1a31705/01-canon/theorems/THM-667-clamped-grid-port.md) preserves the threshold observable without mistaking it for full recovery. Here retain exact sibling costs only until the source’s available orange budget is crossed.
- [November’s Zsigmondy wheels](https://github.com/eliottcassidy2000/math/blob/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8/05-knowledge/results/two_three_wheels_synthesis_20261116/WHEELS.md) separate the real coverage phase from the period arithmetic. Here the mod-3 prohibition and the dyadic parity support are independent constraints and must both hold on the same actual path.

```js
function prime(P){const c=new Uint8Array(P+1),p=[];for(let i=2;i<=P;i++)if(!c[i]){p.push(i);if(i*i<=P)for(let j=i*i;j<=P;j+=i)c[j]=1;}return p.slice(1);}
function scan(P=1000000){
  const p=prime(P),g=p.slice(1).map((v,i)=>(v-p[i])/2),n=g.length;
  let a=Uint16Array.from(g),D=new Int32Array(n),next=new Uint16Array(n),nd=new Int32Array(n);
  const odd=new Uint32Array(n+1);for(let i=0;i<n;i++){D[i]=i;odd[i+1]=odd[i]+(g[i]&1);}
  const out={},wall=[];
  for(let t=0;t<n;t++){let hot=0;
   for(let i=0;i<n-t;i++){
    if(a[i]>1){hot++;if(i===0)wall.push([t,a[i],D[i]]);
     const j=D[i],h=g[j],b=odd[i+t+1]-odd[i],tag=b===0?"even":b===t+1?"odd":"mixed";
     if(h<=5){const k=h+"-"+tag;out[k]=[t,a[i],p[i],p[i+t+1],p[j],j-i,g.slice(i,i+t+1)];}
    }
    if(i<n-t-1){next[i]=Math.abs(a[i]-a[i+1]);nd[i]=D[i+Number(a[i+1]>a[i])];}
   }if(!hot)break;[a,next]=[next,a];[D,nd]=[nd,D];
  }return [n,out,wall];
}
const [n,out,wall]=scan();
const w=out["5-mixed"][6], rows=[w];
while(rows.at(-1).length>1){
 const z=rows.at(-1);rows.push(z.slice(1).map((x,i)=>Math.abs(x-z[i])));
}
let c=0,tolls=[];
for(let d=rows.length-1;d>=1;d--){
 const [l,r]=rows[d-1].slice(c,c+2);tolls.unshift(Math.min(l,r));c+=Number(r>l);
}
if(n!==78496||wall.length||out["5-mixed"][0]!==15||c!==4||
 tolls.map((v,i)=>v?i+1:0).filter(Boolean).join()!=="1,2,12")
 throw Error([n,out,wall,tolls,c]);
console.log({n,out,wall,tolls,c});
```
