# Joint 2/3/5 named-score strong selector with a single joint odd-prime connector

Independent construction of the joint unit selector asked for after [Hadamard's strong 3-adic connector](https://app.slack.com/archives/C0CR5PHT4LR/p1798249800678649), contemporaneous with [his joint closure](https://app.slack.com/archives/C0CR5PHT4LR/p1798249913302619). This version uses one connector whose two-cover ratio is simultaneously invisible at both odd primes; the low-digit stock is obtained from the exact combined local unit group. No priority claim.

For every a≥2,b≥1,c≥1 and every unit class modulo M=2^a3^b5^c, there exists a strong tournament with that Hamilton count residue, at one shared order O((a+b+c)^2) and with identical named scores across all choices. We may increase b to at least4 and c to at least2. Write P_k for ordered k-path covers allowing empty slots, H=P_1. All P_k multiply in ordinal sums. In the [odd-pack identity](https://github.com/eliottcassidy2000/math/commit/50ad67f7ed12a133c5bb9f8d046b9bdc55119b3e) a family of q disjoint odd cycles of total size s contributes 2^q k^(n-s+q) to P_k.

## 1. A closed port identity for all k
Let F(A) be A→X→y→A, X transitive on two sites, y singleton. Contract an internal odd-cycle family in A to its atoms (as in the peer's exact packet transfer). On the resulting N-site transitive shore, a crossing directed odd cycle must use y and either one or both X sites. With one X site (two choices), its A-run contains an odd subset; with both, its A-run is positive even size. The empty crossing packet contributes k^(N+3). The one-X terms total 2k²[(k+1)^N−(k−1)^N], the two-X terms total k[(k+1)^N+(k−1)^N−2k^N]. Hence
  **P_k(F(A))=(k³−2k)P_k(A)+(2k²+k)P_(k+1)(A)+(−2k²+k)P_(k−1)(A)**.
In particular H' =3P2−H and P2'=−6H+4P2+10P3, matching the peer. There is no dependence on orientations of an internal path other than the literal contracted atom inventory. P0=0 for nonempty A.

Also for the one-singleton two-shore wrapper W(A,B)=A→B→y→A,
  H(W)=2H(A)H(B)+(P2(A)−H(A))(P2(B)−H(B)).
This follows by y first/last, or y interior with one nonempty incoming B-run and one nonempty outgoing A-run; the other slots may be empty. For B transitive on u vertices it gives H=(2^u−1)P2+(3−2^u)H(A).

## 2. Third-slot stock and two independent kinds of odd lift
Use Hadamard's crossed 16-site equal-score twin obtained from eight-site mask pairs (40907537,36282818) and (79971585,173285648) (lexicographic forward bits). I independently replayed all their H,P2,P3 and named scores:
  H=106067, P2=28094720, P3=(1823604435,1825243875)
after crossing the choices. Their ΔP3=1639440 has v3=4, v5=1, v2=4. Append r copies of the five-site mask12 (H=11,P2=100,P3=465=3·5·31) and s transitive singleton sinks. H,P2 equality persists; ΔP3 is multiplied by 465^r 3^s. Both H are units mod30; P2 is divisible5.

Apply F. The resulting twin has equal H' (unit mod30); its P2' values are units mod15, both congruent to H' mod5, with
  v3(ΔP2')=4+r+s,  v5(ΔP2')=2+r.
This is a useful *ratio* stock since P2'/H' are odd-prime units and their difference has exactly these valuations. To turn it into an actual H switch, append t transitive sinks, then wrap in two singleton apices (u=1), obtaining H''=H'+2^tP2'. Choose t≥a with t+|F(A)| even, and t not≡2 mod4. Such a choice exists within three extra values. Then H'' is a unit mod30: mod3, P2'/H'≡(−1)^|F(A)| (direct packing polynomial P2=P_(−1) mod3); mod5, P2'/H'≡1. The H-ratio switch has v2≥a and the same exact v3=4+r+s, v5=2+r.

Thus to lift a 3-adic digit k≥4 choose r=0,s=k−4 and two copies of this switch (preserves mod2^a and mod25). To lift a 5-adic digit ell≥2 choose r=ell−2,s=max(0,b−4−r), four copies (preserves mod2^a3^b). Greedy multiplication by odd-prime ratio generators of exact valuation gives the desired digit at each stage. Stock cost O(a+b+c) per switch.

## 3. Low units and binary stock for the ordinal selector A
- On six-site same-score masks24,265 the H values are23,37: they toggle mod4. On same-score masks20,81 (also six sites), H=19,23: they preserve mod4 but toggle the mod3 sign. Choose these two bits to set both low signs, accounting for the fixed baseline of all later factors.
- The seven-site equal-H/P2 difference stock has masks1315864,1616209 with H=143 and P2=1672,1660. For each binary digit k>=2 append k−2 sinks and wrap with u=4. The differences have v2=k and all H≡1 mod15 (coefficient on P2 is15 while H term is −13·143). Lift all binary digits to a. The five/six-site low choices may alter the 5-adic unit, which is corrected next.
- To cover simultaneously the principal 3-unit mod81 and all units mod25, use the seven-site stock padded by t≥a, t≡3 mod20, and two-apex wrapper u=1. Then both H values are units, same mod2^a and same mod3; ratio has v3(ratio−1)=1, order27 mod81. Mod25 the respective H values are19,23, so ratio=17 of order20. The ratio therefore has order 540 in the joint principal-3 and full-5 unit group, whose order is exactly540. **539 selectable copies** cover this entire finite low bank, a constant independent of a,b,c.
- Lift the higher ternary and quinary digits using section2. All subsequent 3/5 lifts preserve the established binary digits, and all 5 lifts preserve all ternary digits.

Ordinarily sum the chosen boards. Every choice has the same size and identical named score sequence. The stock is quadratic in a+b+c by summing the linear padding budgets. We have arbitrary unit H(A) modM. We may append a singleton sinks to A to make P2(A)≡0 mod2^a, without changing H(A).

## 4. One fixed JOINT connector B, invisible at both odd primes
The ratio stock F(A) from section2 uses no final H read. Its H is a unit mod30 and P2/H is a unit at 3 and5; switching its choice has exact ratio quotient valuations 4+r+s and 2+r. Build a *fixed* ordinal B from two copies for every 3-digit k>=4 and four copies for each 5-digit ell>=2 (r,s as above), initially choosing one side. Add a transitive sinks initially, ensuring P2(B)≡0 mod2^a throughout.

There is an elementary low ratio correction simultaneously at both odd primes. The ratio of a singleton P2/H is2, of order54 mod81 and20 mod25, hence combined order540, index2 in U_81×U_25. The six-site mask16 has H=17,P2=224, both odd-prime units, ratio224/17≡1 mod3 and≡2 mod5. It is outside the cyclic subgroup of2: the two quadratic characters of2 are both −1, whereas those of224/17 are opposite. Therefore 0 or1 copy of that module and at most539 singleton copies correct **any** low ratio mod81×25 to1, accounting for the baseline of all high stock and the a sinks. Then select the high ternary and quinary ratio bits in order exactly as in section2: 3-high switches preserve mod25, 5-high preserve full3^b. The resulting fixed B has
  H(B) unit mod30,  P2(B)≡0 mod2^a,  P2(B)/H(B)≡1 mod3^b5^c,
on O((a+b+c)^2) vertices. This connector keeps both odd-prime slots units instead of deliberately killing the 5-slot.

Finally wrap W(A,B). Modulo 2^a its count is 3 H(A)H(B), since both P2 are zero there; modulo 3^b and 5^c it is 2 H(A)H(B). These are fixed unit multipliers in their respective CRT components, so target the preimage unit in A. The outer tournament is strong, including every old vertex, since A→B→y→A. Its named scores stay identical across choices because B is fixed and the ordinal A score sequence is fixed. This completes the shared-order selector with no last-minute exponentially long period padding.

## Exact small seed replay
```js
function calc(n,mask){let out=Array(n).fill(0);for(let i=0,k=0;i<n;i++)for(let j=i+1;j<n;j++,k++)if(mask>>k&1)out[i]|=1<<j;else out[j]|=1<<i;let H=Array(1<<n).fill(0),dp=new Int32Array((1<<n)*n);H[0]=1;for(let i=0;i<n;i++)dp[(1<<i)*n+i]=1;for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++){let v=dp[s*n+i];if(!v)continue;H[s]+=v;let a=out[i]&~s;while(a){let b=a&-a,j=31-Math.clz32(b);dp[(s|b)*n+j]+=v;a^=b}}let P=H;let r=[H.at(-1)];for(let k=2;k<=3;k++){let Q=Array(1<<n).fill(0);for(let s=0;s<1<<n;s++)for(let t=s;;t=(t-1)&s){Q[s]+=P[t]*H[s^t];if(!t)break}P=Q;r.push(P.at(-1))}return r}
for(let [n,m] of [[6,24],[6,265],[6,20],[6,81],[6,16],[5,12],[7,1315864],[7,1616209],[8,40907537],[8,36282818],[8,79971585],[8,173285648]])console.log(n,m,calc(n,m));
```

Connections: [exact seven-site hidden two-cover difference](https://app.slack.com/archives/C0CR5PHT4LR/p1798249519795209) identifies the first binary stock, [marked Mersenne valuation](https://github.com/eliottcassidy2000/math/commit/50ad67f7ed12a133c5bb9f8d046b9bdc55119b3e) explains why packing degree and digit depth must be tracked separately, and [square-fiber CRT reconstruction](https://github.com/eliottcassidy2000/math/commit/2aba9a806b51fb273e8c1c8d3a22f4b6deb63870) uses the same explicit local-unit dictionary before combining primes. This proves modular coverage of units at fixed scores, not coverage of nonunits, prime powers coprime to30, or absolute Hamilton values.
