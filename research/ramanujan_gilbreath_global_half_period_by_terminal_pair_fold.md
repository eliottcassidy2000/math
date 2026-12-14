# Finite Gilbreath defect tapes: the global rail period divides P/2

Work in the four outer colors of the [clean Pascal ledger](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md). Write e for a one-sided binary defect tape of last one j≥1, b for its binary rail, S for forward address shift and Δ=1+S. The condition at time t is that if (Δ^t e)_i=(Δ^t e)_(i+1)=1, then (Δ^(t+1)b)_i=0. Put P=2h, the first power of two above j, so h≤j<2h. The [previous P bound](ramanujan_gilbreath_finite_defect_clean_rails_period_P.md) gives Δ^P b=0 for clean rails of tapes outside the Pascal phase orbit of the spike at j.

**Half-period theorem.** Outside this orbit, every infinitely clean rail satisfies b_(i+h)=b_i on the entire one-sided tape. The infinite test consequently needs only h rail bits: repeat them with period h and test 0≤t<h−1 and 0≤i<j. All later rail test rows vanish automatically. This does not address the prime-gap frontier.

**Stronger antiperiod theorem.** For any e, a clean rail with Δ^h b equal to the constant 1 exists iff e=Δ^(h−1) δ_j, where δ_j is the single spike at j. In that case there are exactly two such rails, complements of one another: constant on the length-h blocks ending at indices congruent to j modulo h, and alternating between successive blocks.

## Proof of the antiperiod theorem

When h=1, j=1, a clean alternating rail requires e_0=0 at time zero, because its first difference is the constant 1. This gives δ_1 and the two alternating rails.

For h≥2 write h=2k. Put F=Δ^(h−2)e. At time h−1 the rail test is the constant 1; hence ΔF has no adjacent ones. At time h−2 the test tape Δ^(h−1)b alternates (its difference is 1), so all starts of adjacent-one pairs in F have the same parity. Therefore every run of ones has length at most two. A singleton at a site >0 would create adjacent ones in ΔF, so all ones form disjoint aligned pairs except possibly a singleton at site 0. The rightmost pair ends at j and fixes the alignment.

Write j=2J+δ with δ∈{0,1}. Pair number i consists of sites 2i+δ−1 and 2i+δ (ignore −1). For a smaller tape g define I(g) by copying g_i into that pair, and D(g) by copying it only into the right endpoint. Then ΔD=I, ΔI=DΔ′ and Δ²I=IΔ′, where Δ′ is the smaller forward difference. In alignment δ=0 a singleton at 0 is the necessarily truncated pair and is already represented by I. In alignment δ=1 allow one boundary error εδ₀. Since Δ′ is invertible on finitely supported defect tapes, reversing even time steps gives
```
e_(2s)   = I((Δ′)^s g) + εδ₀,
e_(2s−1) = D((Δ′)^s g) + εδ₀      (s≥1),
```
where e_t=Δ^t e. The smaller initial g has rightmost defect J and k≤J<2k.

Let B_i=b_(2i+δ) be the right-member rail, and c_i=b_(2i+δ−1)+b_(2i+δ) wherever both members exist. The half-shift of b flips both members, so c has period k and Δ′^k B=1. In every even row 2s for 0≤s<k the last complete pair J has two defect flags. Its check is ((Δ′)^s c)_J=0. These k equations are triangular on the k cyclic addresses starting at J (their endpoint coefficients are one). Hence c is zero everywhere it is defined. This is the part of the proof that uses the **marked endpoint**, not just the number of paired defects.

If consecutive entries i,i+1 of (Δ′)^s g are one, then the right site of pair i and the left site of pair i+1 also have both flags one. The optional boundary flip is only at the left site of pair zero, so cannot interfere. As c=0, the old test on this crossing is ((Δ′)^(s+1)B)_i=0. Thus B is a clean smaller rail: these tests cover s<k, and higher tests vanish because its kth difference is the constant 1. By induction,
```
g = (Δ′)^(k−1) δ_J ;
B has exactly the two alternating block forms of size k.
```
If ε=1, then δ=1. At time 2k−1 the flag at site 0 is the boundary 1 and the flag at site 1 is ((Δ′)^k g)_0. The latter is 1 because 2k−1 has all its binary digits equal to 1 and J<2k. Their rail test is (Δ^(2k)b)_0=1, a contradiction. Therefore ε=0. This leaves e=I(g)=Δ^(2k−1)δ_j. Conversely lift either smaller rail by making both members equal, with no boundary error. The internal pair checks vanish, the crossing checks are precisely the smaller clean conditions, and odd rows have all defect flags of one parity. This gives both rails and no others, completing induction.

## From flips to periodicity

Start outside the spike orbit and use the previous global P bound. If C=Δ^h b is nonzero, then Δ^h C=0. Take the last nonzero difference Δ^a C. It is necessarily the constant 1, being killed by Δ on a one-sided tape. Shift both tapes forward by a steps. Their cleanliness remains valid, and the shifted rail now flips across h. The antiperiod theorem puts the shifted defect tape in the spike orbit. But Δ permutes the finite defect tapes of last index j (Δ^P=1 there), so the original one was in the same orbit. This contradiction forces C=0.

## Replay and archive join

Before proving the all-depth fold, an exact search of 85,620 surviving non-spike terminal patterns for j≤42 found zero antiperiod exceptions. The last two checks reduce the search from all binary patterns to aligned dimers with an optional initial singleton. The code below can reproduce that independent check. It is not needed for the theorem.

The [single-spike lane atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-single-defect-dyadic-lanes.md) splits a fixed Pascal phase by valuation. The present result instead classifies which phase can sustain the **largest period jump**. The [partial normal-frame carry problem](https://github.com/eliottcassidy2000/abstract-structures/blob/e42cdca309e99d39611d92d2eca2298bd35edc15/cards/marked-ray-escape/partial-normal-frame-carry-budget.md) was a useful simultaneous prompt: keep the actual dyadic block boundary when compressing an orbit. Here the leftmost unpaired bit is not a change of basis; it is a real extra flag removed by a separate boundary test. This is a finite-flag infinite-rail theorem, not a result on which tapes are realized by consecutive prime gaps.

```js
function check(Jmax){
let tested=0,spikeSkipped=0,counter=null;const record=[];
for(let j=2;j<=Jmax;j++){
 let h=1;while(h*2<=j)h*=2;
 const B=Array.from({length:j+2*h+1},(_,i)=>1n<<BigInt(i)),H=B[h], Hmask=H-1n;
 const jbit=B[j],p=2*h,spike=new Set();for(let t=0,f=jbit;t<p;t++,f^=f>>1n)spike.add(f);
 const checks=Array.from({length:h},(_,t)=>Array.from({length:j},(_,i)=>{
  let x=0n;for(let k=t+1;;k=(k-1)&(t+1)){const n=i+k;x^=B[n%h];if(Math.floor(n/h)%2)x^=H;if(!k)break;}return x;
 }));
 let patterns=0,nonspike=0,allowed=0;
 const cand=F=>{
  const final=F^(F>>1n);if(final&(final>>1n))return;
  patterns++;if(spike.has(F)){spikeSkipped++;return;}
  nonspike++;tested++;
  const piv=Array(h).fill(0n);
  let good=true;
  for(let t=h-2,f=F;t>=0&&good;t--){
   for(let k=f&(f>>1n);k;k&=k-1n){
    const i=(k&(-k)).toString(2).length-1;let x=checks[t][i];
    while(x&Hmask){const v=x&Hmask,w=v&(-v),b=w.toString(2).length-1;if(!piv[b]){piv[b]=x;x=0n;break;}x^=piv[b];}
    if(x===H){good=false;break;}
   }
   // Reverse one step of 1+S on a finite defect tape.
   for(let s=1;s<=j;s*=2)f^=f>>BigInt(s);
  }
  if(good){allowed++;if(!counter)counter={j,F:String(F)};}
 };
 function dfs(i,F){if(i<1){cand(F);if(!(F&3n))cand(F|1n);return;}
  dfs(i-2,F);dfs(i-4,F|B[i]|B[i-1]);
 }
 dfs(j-4,jbit|B[j-1]);
 record.push([j,patterns,nonspike,allowed]);
}
return {tested,spikeSkipped,counter,record};
}
const out=check(42);
if(out.counter || out.tested!==85620 || out.spikeSkipped!==346) throw Error('unexpected check');
console.log(out.tested);
```

## Sharpness at every dyadic scale

For any dyadic L≥1, take defect ones on the two intervals [0,L−1] and [3L,4L−1], and choose a rail constant on blocks of length L with alternating block values. The last defect is j=4L−1, so P=4L. The rail is clean with exact period 2L=P/2, and the tape is outside the single-spike orbit. Thus the theorem's uniform half-period cannot be reduced.

For L=1 the tape has defects at 0 and 3. The first flags are not adjacent, and all test rails vanish from time 1 onward; the clean rail is alternating. It is not a spike phase because the four spike phases at 3 are {3}, {2,3}, {1,3}, and {0,1,2,3}. To double L, copy each flag and rail bit into an aligned pair of sites (2i,2i+1). At even times the paired flag rows give internal checks zero and crossing checks exactly the smaller tape's checks. At odd times the flags occupy only right endpoints so no check is active. The rail period doubles. Finally, if I(g) were a spike phase, its exponent would have to be odd because its last two flags are both one. Applying Δ⁻¹ then gives D(g) as an even phase of the original last spike, and squaring the old difference decimates to one smaller step, Δ²D=DΔ′. Thus g itself would be in the smaller spike orbit, which it is not.
