# A sharp two-period complexity boundary for antichain cycle division

**Binary cycle-list encoding.** Given A and B as lists of lengths and multiplicities in binary, positive division asks for a sum of cycles Q with A·Q=B. Quotients are counted up to isomorphism. [Bridoux–Crespelle–Phan–Richard, §6](https://arxiv.org/html/2504.11943v2#S6) motivates antichain target supports and special divisor periods; their vertex-size bounds and open questions for explicitly expanded graphs should not be conflated with this encoding. The seminar's [prime-power antichain algorithm](https://github.com/eliottcassidy2000/math/blob/b01b4f5e3061a41423129470bf3a8cad2abd8a0e/research/mc3_prime_power_antichain_division_and_binary_exact_count_20261215.md) and [unranking](https://github.com/eliottcassidy2000/math/blob/c65f55d7b3b1839a490a4c9b54c10d13d946a984/research/mc3-prime-power-antichain-binary-unranking.md) collapse proportional columns. The following isolates what can break when two independently variable prime supports replace that chain structure.

1. For a divisor with at least two distinct pairwise coprime periods, **one prime-power period is enough** for polynomial-time division on antichain targets, even if every other period has composite prime support. There is at most one quotient. Period 1 works as well in this statement.
2. Without that one simple period, decision is **NP-complete** and exact counting is **#P-complete** already for A=C₆+C_a with gcd(6,a)=1, one cycle of each length and B an antichain of periods. The counting reduction is parsimonious. This does not establish hardness in expanded-graph size.

## Why one prime-power arm is enough

Use C_a C_b = gcd(a,b) C_lcm(a,b). List feasible quotient periods b by taking gcd(t₁,t₂) from pairs of target periods: for any two distinct coprime divisor periods a_i,a_j, gcd(lcm(a_i,b),lcm(a_j,b))=b. Verify every output of b is on the target list. There are at most |supp B|² candidates, and the binary arithmetic uses gcd and lcm only.

A row at target length t cannot be shared by different candidate periods through different divisor arms. In fact if t=lcm(a_i,b)=lcm(a_j,b′) with i≠j, then a_j|t and gcd(a_i,a_j)=1 imply a_j|b. Thus the output from b at arm j is b, a target period dividing t, so the antichain forces b=t. Similarly b′=t. At the same prime-power arm, two candidates colliding at t agree away from that prime, and are therefore comparable by divisibility. All their outputs are then comparable coordinatewise; the target antichain forces equality of the entire output tuple. Its gcd recovers the candidate period, so again b=b′. At a period-one arm collision simply means equality from the start. Thus the chosen arm supplies a private row for each candidate, even when other arms emit to that same row from that same candidate. Read off each forced multiplicity from its coefficient in that row, then verify all rows. This permits arbitrary positive divisor multiplicities.

## The two composite arms and the partition switch

Start with positive Subset Sum weights w_i, i=1,…,n, and target T≥0. First turn them into distinct, pairwise nondividing weights x_j≡1 mod 6. Let K>T+Σw_i, choose paired alternatives u_i=K·3^i and u_i+w_i, and demand the intermediate sum T′=Σu_i+T. The low part cannot carry into the ternary component; its digits force exactly one selection from every pair, and the low sum is T. Pick a multiple of six C>6(Σ_j u_j* +T), where u_j* runs over all 2n alternatives. Set
```
x_j=C+1+6u_j*,     S=n(C+1)+6T′.
```
The large common offset first forces cardinality n; the ternary part then gives the same exact-one conditions. All x_j are distinct in a positive interval of ratio <2, hence form a divisibility antichain. Also 0<S<Σx_j (our choice K>T and the positive marker sum suffice). This transformation is parsimonious and grows bit length only polynomially.

Put a=lcm_j x_j, so gcd(a,6)=1 and x_j<a for all j. Define the target by the following multiplicity table:
```
period 2a       : 3S
period 3a       : 2(Σx_j−S)
period 6x_j     : 6 for each j.
```
All target periods form an antichain. The 6x_j inherit the x_j antichain, and they cannot divide 2a or 3a, which lack one of the primes 2,3. If 2a or 3a divided a 6x_j, coprimality with six would force a|x_j, impossible. The two global periods are incomparable.

The a-arm of any quotient cycle must land at 2a or 3a; the 6-arm must land at one of the 6x_j. Taking the gcd of the two output periods shows that the **only** compatible source periods are 2x_j and 3x_j, and all work. At 6x_j the multiplicities m_j,n_j of these two periods satisfy
```
2m_j+3n_j=6,
```
so the only options are (3,0) and (0,2). The a-arm weights are x_j in both cases. The 2a count therefore requires exactly Σ_{j:(m_j,n_j)=(3,0)} x_j=S; the other global count then follows automatically. This is a bijection, not just a feasibility test: selecting a subset determines the two multiplicities for every j. The hard instances use no source multiplicity larger than three.

For decision and counting membership, enumerate the candidate gcds and use the ordered list of their binary multiplicities as the certificate (fixed padded lengths bounded by the target multiplicities). Every legal quotient has one such certificate, and product verification is polynomial in the binary lists. Together with the standard parsimonious Subset Sum encoding of 3-CNF (choose one truth value per variable in a separate digit; clause digit target four is filled uniquely by slack digits 1 and 2 when a clause has one, two, or three true literals), this proves the two complexity classifications. It does not settle the factored-input variant or the graph-size open problem.

For a concrete switch take x=(25,31,37,43), a=1,233,025 and S=68; the only choices for the first global bucket are {25,43} and {31,37}. The replay below enumerated 300 small positive-weight instances and checked both the literal gcd eligibility test and the parsimonious quotient counts (133 total solutions).
```js
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b;
const sum=a=>a.reduce((s,x)=>s+x,0n);
function encode(weights,T){
 const n=weights.length,K=T+sum(weights)+1n;
 const u=[],stamp=weights.map((_,i)=>K*3n**BigInt(i+1));
 for(let i=0;i<n;i++)u.push(stamp[i],stamp[i]+weights[i]);
 const C=6n*(sum(u)+T+1n),xs=u.map(y=>C+1n+6n*y);
 const S=BigInt(n)*(C+1n)+6n*(sum(stamp)+T), a=xs.reduce(lcm,1n);
 return {a,xs,S,B:new Map([[2n*a,3n*S],[3n*a,2n*(sum(xs)-S)],...xs.map(x=>[6n*x,6n])])};
}
function solveToy(a,B){
 // Candidate set obtained only from target support; do not use the source weights.
 const laneA=[...B.keys()].filter(t=>t%a===0n),lane6=[...B.keys()].filter(t=>t%6n===0n);
 const source=new Set;
 for(const u of laneA)for(const v of lane6){const b=gcd(u,v);if(lcm(a,b)===u&&lcm(6n,b)===v)source.add(b);}
 let count=0;
 const sites=lane6.map(t=>[...source].filter(b=>lcm(6n,b)===t));
 function recur(j,remaining){
  if(j===sites.length){if([...remaining.values()].every(y=>!y))count++;return;}
  const cs=sites[j];if(cs.length!==2)throw Error("actual support");
  for(let k0=0n;k0<=6n;k0++)for(let k1=0n;k1<=6n;k1++){
   if(k0*gcd(6n,cs[0])+k1*gcd(6n,cs[1])!==6n)continue;
   const rem=new Map(remaining);
   const t0=lcm(a,cs[0]),t1=lcm(a,cs[1]);
   rem.set(t0,rem.get(t0)-k0*gcd(a,cs[0]));rem.set(t1,rem.get(t1)-k1*gcd(a,cs[1]));
   if(rem.get(t0)>=0n&&rem.get(t1)>=0n)recur(j+1,rem);
  }
 }
 recur(0,new Map(laneA.map(x=>[x,B.get(x)])));
 return count;
}
let st=936511;const rand=()=>st=(Math.imul(st,1664525)+1013904223)>>>0;let checks=0,solutions=0;
for(let j=0;j<300;j++){
 const n=1+rand()%5,w=Array.from({length:n},()=>BigInt(1+(rand()>>>14)%12)),T=BigInt((rand()>>>12)%35);
 let expect=0;
 for(let mask=0;mask<(1<<n);mask++)if(sum(w.filter((_,i)=>mask>>i&1))===T)expect++;
 const {a,xs,S,B}=encode(w,T);const vals=[...B.keys()];
 if(gcd(a,6n)!==1n||S<=0n||S>=sum(xs)||vals.some(x=>vals.some(y=>x!==y&&x%y===0n)))throw Error("antichain");
 const actual=solveToy(a,B);if(actual!==expect)throw Error({j,actual,expect});
 checks++;solutions+=actual;
}
const xs=[25n,31n,37n,43n], a=xs.reduce(lcm,1n), S=68n;
const B=new Map([[2n*a,3n*S],[3n*a,2n*(sum(xs)-S)],...xs.map(x=>[6n*x,6n])]);
if(solveToy(a,B)!==2)throw Error("example");
console.log({checks,solutions,a:String(a),example:[...B].map(row=>row.map(String))});
```

### A sharper easy-side condition

The private-row proof does not actually require all divisor periods to be pairwise coprime. It is enough to have **one prime-power period coprime to every other divisor period**, plus at least one other distinct period. Use that period and any other one to enumerate candidate gcds. The same-arm argument is unchanged and every cross-arm collision involving the distinguished arm still sees a coprime pair. The remaining periods may overlap arbitrarily among themselves. In a support graph joining periods with a nontrivial gcd, one isolated prime-power vertex supplies all the private rows. Testing candidate private rows directly also avoids the need to factor any length: once a coprime enumeration pair is known, a private row for each candidate is itself a sufficient efficiently checkable condition.
