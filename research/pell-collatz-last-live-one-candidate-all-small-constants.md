# One possible exception per Pell depth, and none for small terminal constants

[Euler's exact last-live filter](./pell-collatz-last-live-spill-finite-exception-filter.md) bounds the possible excess halving exponent j and tests one odd residue for each j. The candidates across different j can be combined into **one physical input per depth**. This also gives an all-depth theorem when the terminal constant c is 1 or 3, and extends the finite exclusion to h=6144 with no scan of Pell heights.

Keep d=3^h, E=B_h, and the terminal integer c from the [last-spill boundary compiler](./pell-collatz-last-live-spill-exact-dyadic-gate-density.md). In the winning class put n=(d y+1)/2^E. It is positive and even. The final plus and minus outputs are oddpart(n) and n−c. Any failure of strict reversal therefore requires n−c≤oddpart(n)≤n/2, so **n≤2c**. Independent of the excess valuation, integrality of the original input requires n≡2^(−E) mod d. Take the least positive *even* representative n₀ of that congruence (period 2d).

The descending-power integer recurrence for c satisfies
     
    c_i ≤ (c_(i−1)+3^(h−i))/2,
    c_h ≤ (3/2)^h−1+2^(−h) < d/2.
     
Thus the exception interval fits inside a single period, and there is at most one candidate: n=n₀. The exact test is n₀≤2c and n₀−c≤oddpart(n₀). It produces the original input y=(2^E n₀−1)/d if it passes. Positivity and parity are automatic for that integer y; its winning class fixes the named minus word. This compact check loses none of Euler's original variable-depth exceptions.

## All depths with c≤3

The constant c is positive and odd, so this means c=1 or 3. Then the only possible even n≤2c coprime to 3 are n=2 or 4. Such a case would require 2^(E+1)≡1 or 2^(E+2)≡1 mod 3^h. The order of 2 mod 3^h is 2·3^(h−1), by the lifting-the-exponent identity v₃(4^u−1)=1+v₃(u) and the parity requirement on the exponent. But the recurrence gives c_(i−1)≤3^h/2^(i−1), so the numerator at step i is at most 2·3^h/2^(i−1). Summing the corresponding log₂ bounds gives
     
    E ≤ h² log₂3 − h(h+1)/2 + 2h.
     
For h≥3 this upper bound plus two is strictly below 2·3^(h−1) (check h=3; the quadratic bound grows by a factor less than three per step). At h=2 direct calculation gives E=3, so both exponents are below six. At h=1 the single tie y=1 remains. Thus no larger-depth exception can occur while c≤3; the theorem does not bound how often the terminal constants stay that small.

## Deeper finite exact test

The one-residue program below checks h=1,...,6144. Every h>1 already fails n₀≤2c, so the odd-part comparison is not needed there. The largest terminal c in the range is 2527 at h=6014; it is not claimed globally bounded. This result excludes even input heights not obtained by Pell addresses, and does not assert a theorem for all remaining h.

The [joint continuation gate](./pell-collatz-adjacent-rungs-joint-continuation-gate.md) exploits a common dyadic marked input, the [near-cut integral Moore hole](./moore57-near-optimal-cuts-first-six-deficits-excluded.md) shows a small defect budget eliminating most residues, and the [finite prime-power square reader](./chord-layer-deep-prime-power-reader-exact-prime-search.md) also discards a congruence class by comparing to the actual finite window. Here the integer loss condition forces a window shorter than one entire odd residue period before any search is done.

\`\`\`js
function invpow2(B,d){let s=1n,a=(d+1n)/2n;while(B){if(B&1)s=s*a%d;a=a*a%d;B>>=1;}return s}
function calc(H){
 let d=1n,low=999999n,wins=[],maxc=[0,"1"],counts=[0,0], factors=[];
 for(let h=1;h<=H;h++){
  d*=3n;let c=1n,E=0,p=d;
  for(let i=0;i<h;i++){p/=3n;c+=p;while(!(c&1n)){c>>=1n;E++;}}
  let n=invpow2(E,d);if(n&1n)n+=d;
  if(n>2n*c)counts[0]++;
  else {counts[1]++; let x=n;while(!(x&1n))x>>=1n; if(n-c<=x)wins.push([h,E,String(c),String(n),String((2n**BigInt(E)*n-1n)/d)]);}
  if(BigInt(maxc[1])<c)maxc=[h,String(c)];
 }
 return {H,counts,wins,maxc};
}

const z=calc(6144);
if(JSON.stringify(z.counts)!=="[6143,1]"||
   JSON.stringify(z.wins)!=='[[1,1,"1","2","1"]]'||
   JSON.stringify(z.maxc)!=='[6014,"2527"]') throw Error(JSON.stringify(z));
\`\`\`
