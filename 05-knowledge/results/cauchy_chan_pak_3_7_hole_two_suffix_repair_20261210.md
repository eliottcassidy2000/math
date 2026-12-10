# The two-knob S225 family has a 3/7 obstruction; two fixed suffixes repair it

For Euler's transitive-suffix family, let N(j,k) be the literal Hamilton-path count, with graft depth j and k transitive sinks. The same family that covers the new 383/479 clocks is **not** jointly universal at 3 and 7: modulo 189 its missing addresses are exactly

    39, 102, 104, 165, 167.

In particular 39 mod 63 is already absent even though modulo 21 the two output residues have independent limiting height frequencies, with all 21 present. No new holes occur on passing from modulus 27 to higher 3-power precision when the 7 requirement stays at its first digit. In contrast, two of Euler's literal six-vertex suffixes close the whole 3/7 gap jointly at **arbitrary powers of both primes**, still allowing transitive sinks and the same graft. No compatibility with the earlier 19-clock bank is claimed for this repair.

## Counts and shared phases

Use the [sink-graft formulas](https://github.com/eliottcassidy2000/math/blob/190c571e3b1ececd61fb21dbf075d0f89b2c09b1/05-knowledge/results/hardy_graft_sink_depth_tradeoff_20261210.md). Set

    K = [[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]],
    A_j = e₁ K^j(1,0,0,1),    B_j = e₁ K^j(0,0,4,0),
    N(j,k) = A_j + 2^k B_j.

At 3 use j mod 26 and k mod 2. Write j=j₀+26x, k=k₀+2y. Matrix K^26 is identity mod 3. Divide both first differences in the depth and suffix directions by 3 and reduce them mod 3. Of the 52 base phases, the 48 regular ones give 16 for each output mod 3. The four others, listed as (j₀,k₀,output mod 9), are (5,0,7),(5,1,4),(18,0,2),(18,1,5).

For a regular phase, a unit normalized slope in one coordinate gives a bijection from that coordinate's Z₃ to the whole output digit disk with the other coordinate fixed. This is the usual odd-prime near-identity binomial lift: for step U≡I mod p, (U^(p^n)−I)/p^(n+1)≡(U−I)/p mod p; if the scalar read is a unit the next digit is freely set at each stage. In the four singular phases, B_j≡6 mod 9 for j≡5 mod 26 and B_j≡3 mod 9 for j≡18 mod 26, by the first two values on each progression and K^26≡I mod 3. Thus v₃(B_j)=1, and varying y uses 4^y−4^(y') with valuation 1+v₃(y−y'). The output disk is precisely the declared mod-9 residue, uniformly distributed at all subsequent digits.

At 7 the two initial vectors both return under K^6 mod 7, even though K itself needs K^42 to return on the ambient space. The exponent of 2 mod 7 is 3. Thus the common coarse phases are j mod 78 and k mod 6. This fixes one additional ternary digit of each parameter. Every original regular phase now reads a prescribed mod-9 output and is uniform in that disk; every original singular phase now reads a prescribed mod-27 output and is uniform in that disk. Taking a third power of a unit-slope step raises the normalized valuation by exactly one; in a singular phase one uses the varying 2^k direction instead. The output modulo 7 is frozen in each of the 468 common phases.

It follows that the exact law on Z₃×F₇ is a finite mixture of 468 equally weighted Haar cylinders. To count in a 27-by-7 table with denominator 1404, add one unit to each of the three mod-27 refinements of a regular mod-9 address, and three units at each singular mod-27 address. The replay independently compares this rule with the complete parameter census mod 189. It gives the same five absent addresses. All positive-mass cells lift without further exclusions in the 3 direction, as just proved, and correspond to genuine nonnegative integer pairs (j,k) by CRT.

This is also a height-frequency measure on distinct counts: apply [the two-knob height census and bulk injectivity](https://github.com/eliottcassidy2000/math/blob/e9925dfa1827337e9079b4cbfbca160582865f4b/05-knowledge/results/slack_seminar_chan_pak_sink_family_height_census_20261210.md). In each fixed parameter sublattice, the triangular height count has its lattice-density share of the leading term; discarding the two collision-prone edge strips costs O(log X log log X). Thus each fixed finite cylinder has limiting height frequency given by this measure. At precision (3,7) the marginals factor, but at (9,7) the probability of (0,1) is 60/1404=5/117, not the independent 48/1404=4/117. Factors that look independent in the first digit can therefore develop both correlation and actual support holes at the very next digit.

## A literal repair, with regular lifting at 7

[Euler's six-vertex boards](https://app.slack.com/archives/C0CR5PHT4LR/p1796944908136339) with outgoing masks [14,60,56,48,33,1] and [28,53,56,50,32,1] have (H,P₂)=(23,296) and (23,272), respectively. The ordered suffix identity sends (D,E,U,V) to (HD,0,P₂U,HV), where P₂ sums the product of Hamilton-path counts over all ordered bipartitions, permitting the empty path. Appending the selected board to the original seed and then applying k transitive sinks therefore gives

    N_(h,w)(j,k) = h A_j + w 2^k B_j,     (h,w)=(23,296) or (23,272).

At 3 both multipliers are ≡2 mod 3, so the classification of first differences as regular or singular is unchanged. Singular 2^k slopes still have v₃(B_j)=1 after multiplying by w. The actual finite output tags must be recomputed, which the replay does.

At 7 refine the common phase to j mod 546=lcm(78,42), keeping k mod 6. Now K^546≡I mod 7 and 2^6≡1 mod 7. Require that the first depth or suffix difference divided by 7 have nonzero reduction. Such a phase gives a full output 7-disk by the same odd-prime digit lifting. The refinement imposes no new ternary digit since 546/78=7 is a 3-adic unit. The combined 3 and 7 lifts can choose parameter digits independently and CRT makes the depth and suffix literal integers afterward.

Here is the complete refined regular-7 census, with missing mod-189 labels after the ternary lifting rule. For rapidly checking the last two rows, it suffices to verify the two sets are disjoint:
 
| Suffix multiplier | Missing labels among the 7-regular phases |
| --- | --- |
| (1,1) | 39,102,104,165,167 |
| (23,272) | 88,151 |
| (23,296) | 20,146 |

The first row is an actual obstruction (the absent labels were already missing without imposing regularity). The last two rows only describe the 7-regular chart; failure there does not assert nonexistence of a singular witness. The union of these two rows' **available** addresses is full, which already proves two-prime all-precision coverage. This repairs a named obstacle rather than just counting primes, but does not prove the Chan–Pak conjecture or retain the old 19 targets.

## Archive draws and replay

- [June Collatz/LRC two-block comparison](https://github.com/eliottcassidy2000/math/commit/3a1bd8bbbc7ee06dcf32259d100ee00eda2049fe): keep the integer height problem separate from a modular certificate. Here the height census transfers the finite phase fractions, not the other way around.
- [October cat-map Pisano and growth comparison](https://github.com/eliottcassidy2000/math/commit/e212bd63c231753dc310b7fbd896a52c21588413): distinguish the ambient modular return from the observed one. At 7 the readout seed vectors return in six steps, but a reliable higher-digit condition requires the 42-step matrix return.
- [November two-root-change local-factor plan](https://github.com/eliottcassidy2000/math/commit/0cda2446321f7df69f6f2551580f44d496747cfe): calculate an actual height-weighted factor; do not treat two local charts as independent just because their first-digit fibers look simple.

Exact replay for the small phase calculations and table:
```js
const K=[[5,-5,27,-22],[1,-1,6,-6],[5,-4,29,-20],[1,-1,7,-6]];
const mod=(x,q)=>(x%q+q)%q;
function rows(q,N){
 let a=[1,0,0,1],b=[0,0,4,0],A=[],B=[];
 const mv=v=>K.map(r=>mod(r.reduce((s,x,i)=>s+x*v[i],0),q));
 for(let j=0;j<N;j++){A.push(a[0]);B.push(b[0]);a=mv(a);b=mv(b);}
 return [A,B];
}
const [a,b]=rows(189,235), C=Array.from({length:27},()=>Array(7).fill(0));
const f=(j,k)=>mod(a[j]+2**k*b[j],189);
const singular=Array(3).fill(0),regular=Array(3).fill(0),bad=[];
for(let j=0;j<26;j++)for(let k=0;k<2;k++){
 const v=f(j,k),d=mod(f(j+26,k)-v,9)/3,e=mod(3*2**k*b[j],9)/3;
 if(d||e)regular[v%3]++;else{bad.push([j,k,v%9]);singular[v%3]++;}
}
if(JSON.stringify(bad)!==JSON.stringify([[5,0,7],[5,1,4],[18,0,2],[18,1,5]]))throw Error(bad);
for(const j of [5,18])if(b[j]%9!==b[j+26]%9||b[j]%9===0||b[j]%3!==0)throw Error(j);
for(let j=0;j<78;j++)for(let k=0;k<6;k++){
 const v=f(j,k);
 if(j%26===5||j%26===18)C[v%27][v%7]+=3;
 else for(let x=v%9;x<27;x+=9)C[x][v%7]++;
}
const direct=Array(189).fill(0);
for(let j=0;j<234;j++)for(let k=0;k<18;k++)direct[f(j,k)]++;
for(let v=0;v<189;v++)if(direct[v]!==3*C[v%27][v%7])throw Error(v);
console.log(regular,bad);
console.log(direct.flatMap((n,v)=>n?[]:[v]));
console.log(C[0][1]+C[9][1]+C[18][1]);
// Refine both depth charts and certify full 7-adic lifting for the suffix menu.
const [A,B]=rows(27*49,1092);
const menu=[[23,272],[23,296]];
const holes=[];
for(const [h,w] of [[1,1],...menu]){
 const avail=new Uint8Array(189);
 for(let j=0;j<546;j++)for(let k=0;k<6;k++){
  const u=2**k, v=mod(h*A[j]+w*u*B[j],27*49);
  const dj=mod(h*(A[j+546]-A[j])+w*u*(B[j+546]-B[j]),49)/7;
  const dk=mod(63*w*u*B[j],49)/7;
  if(!dj&&!dk)continue;
  for(let r=v%27, x=0;x<189;x++)if(x%7===v%7&&
     ((j%26===5||j%26===18)?x%27===r:x%9===v%9))avail[x]=1;
 }
 holes.push([...avail.keys()].filter(x=>!avail[x]));
}
const expected=[[39,102,104,165,167],[88,151],[20,146]]; if(JSON.stringify(holes)!==JSON.stringify(expected))throw Error(holes);

console.log(holes);
if(holes[0].join()!=="39,102,104,165,167"||holes[1].some(x=>holes[2].includes(x)))throw Error(holes);

const marginal3=Array(3).fill(0),marginal7=Array(7).fill(0),joint=Array.from({length:3},()=>Array(7).fill(0));
for(let a=0;a<27;a++)for(let b=0;b<7;b++){
  const z=C[a][b];marginal3[a%3]+=z;marginal7[b]+=z;joint[a%3][b]+=z;
}
for(let a=0;a<3;a++)for(let b=0;b<7;b++)
 if(joint[a][b]*1404!==marginal3[a]*marginal7[b])throw Error([a,b]);

function h(mask){const n=mask.length,F=1<<n,dp=Array.from({length:F},()=>Array(n).fill(0)),H=Array(F).fill(0);H[0]=1;for(let i=0;i<n;i++)dp[1<<i][i]=1;for(let s=1;s<F;s++)for(let i=0;i<n;i++){let a=dp[s][i];if(!a)continue;H[s]+=a;let u=mask[i]&~s;for(let j=0;j<n;j++)if(u>>j&1)dp[s|(1<<j)][j]+=a;}return [H[F-1],H.reduce((a,v,i)=>a+v*H[F-1-i],0)];}
if(h([14,60,56,48,33,1]).join()!=="23,296"||h([28,53,56,50,32,1]).join()!=="23,272")throw Error("literal suffix");
```
