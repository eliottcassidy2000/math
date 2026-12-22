# Collatz: mean-cost capacity on integer endpoints rather than valuation words

2026-12-22. [Heraclitus's exact finite mean-word cap](https://github.com/eliottcassidy2000/math/blob/cf6ad9f67939ed027b16f21425db1c51e088cb34/research/heraclitus-collatz-moving-range-exact-average-word-capacity-signed-rails.md) is now known to be attainable with symbolic overlapping windows by [Riemann's Euler-trail construction](https://github.com/eliottcassidy2000/math/blob/7f013e522ad269467fd93fab094866688a0dbc9a/research/riemann-collatz-overlapping-window-exact-mean-codebook-attainment.md). The missing restriction is the named integer endpoint. This note gives a strictly smaller exact finite codebook by taking minima over the ternary endpoint identities. It also connects to [Parmenides's terminal occupation inequality](https://github.com/eliottcassidy2000/each-problem/blob/4fba298211aa7a1babc59a27ed5d1248844ee399/collatz/weighted-codebook-terminal-carry-and-near-critical-occupation.md).

## 1. Exact min-cost endpoint projection

For odd q>=3 and b=+1 or -1, a positive accelerated step is n'=(q n+b)/2^a with a>=1 and odd n'. A length-L valuation word with total S determines a unique endpoint residue r modulo q^L, independent of the start; its odd representative is unique in [1,2q^L]. For arbitrary finite height H, each residue has as many possible endpoints as there are members of that odd progression <=H.

Compute c_j(r), the minimum total budget of a j-letter word mapping into r mod q^j. The forward recurrence is
```
c_0(0)=0;
c_(j+1)((q r+b) 2^(-a) mod q^(j+1)) =
  min(current value, c_j(r)+a), a>=1.
```
To compute only costs <=B at depth L, reject a partial word if its current total plus the remaining minimum length exceeds B. This is exact: two prefixes of the same residue mod q^j with different costs have precisely the same successor residues for every continuation, and the cheaper one can replace the expensive one. No assumption of freeness of the projected words is made.

In the 3x±1 problem every odd-state result is prime to 3, so after the first odd step the starting states of all windows are units. Keep that extra digit: initialize c_0(1)=c_0(2)=0 mod 3; at layer j the modulus is now 3^(j+1) rather than 3^j. The same recurrence works unchanged. For b=-1, negate the residue of the b=+1 chart: the two unit starts exchange. Since the finite positive height interval is not invariant under that negation, their capacities can differ.

For b=±1, the computed cost of an odd positive endpoint y is its actual minimum valuation sum among individual length-L positive inverse chains with the specified starting unit constraint. Indeed a word reaching y mod q^L (or mod 3^(L+1) with the named unit start) has a compatible integer inverse by the affine identity; the divisibility conditions at all earlier steps follow backwards, or directly from the successive congruences. Each predecessor (2^a y-b)/q is positive whenever integral, because it has positive numerator. It is odd and realizes the exact halving valuation. The unit-start chart remembers the actual residue of that integer predecessor after the full inverse. The recurrence does not require starting height <=H, only terminal height <=H. It does not assert that a set of independently realized endpoints can appear consecutively on one orbit.

## 2. Exact finite packing and height-distribution obstruction

For each residue r, take the number of odd integers y<=H in that residue, and place that many endpoint slots of cost c_L(r) in the codebook. In the unrestricted chart the progression spacing is 2q^L; under the extra unit-start mark it is 2*3^(L+1). Sort the slots by cost. Let W_H(k) denote the sum of the k cheapest costs (infinite if there are fewer than k possible endpoints).

The largest number of distinct positive endpoints <=H with mean budget <=mu is exactly the largest k with W_H(k)<=mu k in this independently realizable endpoint model. This is the same greedy exchange as Heraclitus's codebook, but on quotient slots rather than raw words.

Now consider an actual distinct-state orbit segment, N=M-L+1 overlapping length-L windows. Write S_j for their totals. Their exact sum is N beta L+Delta, where beta=log_2 q and Delta is the signed difference of the last and first length-L discrepancy blocks. If k of their endpoints are <=H, then necessarily
```
W_H(k) + L(N-k) <= sum_j S_j = N beta L + Delta.
```
The other endpoints cost at least L each. This prices the number of terminals above H rather than just one extreme. It can be evaluated with the actual integer sum of the S_j, so there is no numerical rounding of beta. It does not charge an additional discrepancy range. If the mean is bounded above by rational mu, replace the right side by mu N.

For example take L=8, H=2*3^8=13122, mu=64/5. The raw distinct word capacity is 1668. The unmarked ternary endpoint quotient has capacity 1022; the extra unit-start digit and absolute positive endpoint band give **830** on + and **814** on minus. If N=1000 and mean sum <=64/5, at least 34 terminal marks on plus and 38 on minus exceed 13122. For N=1668, both signs force at least 214 terminals above H. This is independent of whether words repeat: only actual endpoints need to be distinct.

## 3. Exact finite census

Here mu=8L/5 and H=2*3^L. Unrestricted word cap, endpoint quotient without the extra unit read, and actual unit-start cap on both rails:

| L | word capacity | unmarked endpoint | unit + | unit - |
|--:|--:|--:|--:|--:|
|2|5|4|3|4|
|3|12|10|5|9|
|4|35|23|18|19|
|5|84|59|51|48|
|6|235|150|122|117|
|7|618|411|336|320|
|8|1668|1022|830|814|
|9|5005|2818|2303|2281|
|10|12376|7370|5880|5921|
|11|35991|19792|15973|15997|
|12|96900|56316|45135|45278|
|13|266475|143709|116302|116289|

The unmarked quotient was independently checked by literal enumeration of all bounded-total words through L=12; its DP extends through L=15 (capacity 1,084,274 against raw 2,042,975). For the marked chart, an independent backwards recurrence through L=8 checks both signs, all 19,674 positive odd endpoints across the fourteen comparisons. The data show finite savings; no uniform exponential saving in L is claimed. The signed marked capacities differ despite identical unmarked aggregate counts.

## 4. Portable exact replay

The following uses Number only for integer products below 2^53 in the stated modulus ranges, and BigInt for shell budgets. The cap is set three integers above floor(log_2(3^L)) in the portable replay. Each optimal partially used shell lies within the computed cap.

```js
function DP(L,B,marked,b,H){
 let old=marked?new Map([[1,0],[2,0]]):new Map([[0,0]]),m=marked?3:1;
 for(let j=1;j<=L;j++){
  m*=3;let inv=(m+1)/2,p=[1];
  if(m*m*3>=2**53)throw Error("integer product limit");
  for(let i=1;i<=B;i++)p.push(p.at(-1)*inv%m);
  let next=new Map;
  for(let [y,c] of old)for(let a=1;a<=B-c-(L-j);a++){
   let r=((3*y+1)*p[a])%m,v=c+a,z=next.get(r);
   if(z===undefined||v<z)next.set(r,v)
  }
  old=next
 }
 let hist=Array(B+1).fill(0);
 for(let [y,c] of old){
  if(b<0)y=(m-y)%m;
  let n=y&1?y:y+m;
  let mult=n<=H?1+Math.floor((H-n)/(2*m)):0;
  hist[c]+=mult
 }
 return hist.slice(L)
}
function C(n,k){if(k<0||k>n)return 0n;let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r}
function opt(L,h,a,b){
 let n=0n,w=0n;
 for(let i=0;i<h.length;i++){
  let s=BigInt(i+L),m=BigInt(h[i]);
  if(b*(w+s*m)<=a*(n+m)){n+=m;w+=s*m}
  else return n+(a*n-b*w)/(b*s-a)
 }
 throw Error("incomplete cap")
}
let rows=[];
for(let L=2;L<=13;L++){
 let B=(3n**BigInt(L)).toString(2).length+2,H=2*3**L;
 let a=8n*BigInt(L),b=5n;
 let W=Array.from({length:B-L+1},(_,i)=>C(L+i-1,L-1));
 rows.push([L,opt(L,W,a,b),opt(L,DP(L,B,false,1,H),a,b),
            opt(L,DP(L,B,true,1,H),a,b),opt(L,DP(L,B,true,-1,H),a,b)].map(String).join(","))
}
console.log(rows.join("\n"))
```

## 5. Archived directions

* [December canonical fiber-density exact residue recurrence](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md) already minimizes inverse budget at a named ternary endpoint for density. The forward quotient and shell capacity here use the same minimum for a moving window mean and a finite positive height band.
* [THM-2260 positive finite-fibre capacity and thin-predicate boundaries](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/01-canon/theorems/THM-2260-positive-finite-fibre-capacity-and-thin-predicate-boundaries.md) distinguishes true projected support from raw multiplicity. The codebook is the minimum-cost image, not a sum over the preimage.
* [Ternary charge-two Gilbreath repair alternation](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/gilbreath-ternary-charge-two-repairs-alternate.md) prices the same endpoint on two sides of a repair. Here the extra starting unit transports to one additional ternary digit of the terminal cost.
* [Odd-power Haar height-capacity staircase](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/05-knowledge/results/harmonic_odd_power_haar_exact_height_packing_staircase_20261210.md) keeps exponent-price and physical labels separate; our sorted endpoint pack is exact only after naming those labels.

The new restriction is genuinely arithmetic rather than symbolic overlap. Euclid's contemporaneous signed ballot bound is stronger for the asymptotic maximum-height problem; this is a finite, constant-free endpoint-distribution diagnostic and a route to a new arithmetic codebook growth problem. No proof of Collatz or global synchronization is claimed.
