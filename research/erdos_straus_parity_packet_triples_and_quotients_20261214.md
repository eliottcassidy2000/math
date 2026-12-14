# Three-copy parity packets strengthen the Erdős–Straus row test

**Proved, fixed denominator only.** The [safe-prime packet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a86554af04ed20131f045e73eb45d50ff3462e89/abstract-concepts/tate-noisy-mixed-count-bank-and-pin-multicover.md) uses a matching of pairs of nonsquare factors plus one reserved nonsquare. Keep both parity layers of each packet instead. This yields an exact optimizer for any chosen packet width and a strict improvement already at width three: the row for p=2357 with first denominator 595 is certified, although even the stronger parity-aware width-two optimizer misses it.

## Parity-aware packet certificate

Use the [signed-divisor Cayley criterion](https://github.com/eliottcassidy2000/math/blob/main/research/erdos-straus-antipodal-divisor-graph-quotient-expansion.md) or, with both targets, the [two-layer factor graph](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood_erdos_straus_factor_graph_safe_prime_cayley_20261213.md). Fix x prime to p, with m=4x−p an odd prime congruent to 3 mod 4. The residue group splits as {±1}×C_s, s=(m−1)/2 odd, with each nonzero residue uniquely written as its sign times a square. For each prime factor occurrence of x use one of exponents −1,0,1; negative means the inverse. If a prime occurs e times, this captures exactly the full interval [−e,e], so even repeated primes are correctly budgeted.

Take a partition of factor copies into disjoint packets. For packet P let S_P(e) be its set of square coordinates reachable with sign parity e in {0,1}, empty when impossible. Choose one parity per packet, with total parity odd, and require each selected set to be nonempty. For s prime, Cauchy–Davenport gives the sufficient condition
```
sum_P (|S_P(e_P)|−1) ≥ s−1.
```
The selected odd layer then covers the square group, including coordinate one, so the signed box contains −1. Square singleton packets cost no parity and add two to this budget unless their direction is trivial. The previous reserved-singleton matching is a special case of width two; if all nonsquares come in pairs, it is also possible to set one pair odd without reserving a copy. Larger packets retain both sign layers and can preserve more legal moves. For three nonsquare factors with square coordinates u,v,w, the odd layer is the union of the three inverse singleton pairs with the eight products u^±1 v^±1 w^±1. All of those positions spend each named copy at most once.

For fixed width b the exact optimum *of the prime-order size certificate* is a subset dynamic program: for an unused copy set T and target parity q, let the score be the maximum over packets P⊆T containing the least named copy, |P|≤b, and possible packet parities e, of |S_P(e)|−1 plus the optimum for (T\P,q xor e). Empty/odd is impossible; empty/even has score zero. This counts all disjoint partitions and parity assignments, not all successful rows. A failed size certificate may still contain the antipode.

## Composite half-cycle extension

Keep one fixed partition and parity assignment. For every proper quotient by H<C_s require
```
sum_P (|image(S_P(e_P) in C_s/H)|−1) ≥ [C_s:H]−1.
```
By [Kneser's addition theorem](https://arxiv.org/abs/1303.3539), if the packet sum were proper, its stabilizer H would be proper and its projected sum would have size at least one plus the left side, hence fill the quotient. Its preimage is the whole group, a contradiction since the sum is H-periodic. The same choices must serve all quotients for this argument: separately optimizing each quotient does not supply a fixed sumset. This transfers the packet test to composite odd s without mistaking a large support in one projection for a simultaneous witness.

## A strict witness and exact replay

For x=595=5·7·17 and m=23 the three factors are nonsquares of three distinct nonidentity inverse types. A pair plus an odd singleton yields at most 4+1=5. The odd triple produces all eleven square coordinates and earns ten. In particular 7 and 85 are opposite divisor residues modulo 23. This gives the checked identity
```
4/2357 = 1/595 + 1/65996 + 1/801380.
```
The replay checks 24,869 rows that survive the filters and fail width two; 90 pass width three, all at m=23 in this range. Each new positive is checked against an ungrouped full signed residue walk. This does not prove that every prime admits a passing row.

```js
const mods=[7,11,23,47,59,83,107,167,179,191,227,263,347];
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true};
const fac=x=>{const f=[];for(let d=2;d*d<=x;d++)while(x%d===0){x/=d;f.push(d)} if(x>1)f.push(x);return f};
const pow=(a,b,m)=>{let r=1;while(b){if(b&1)r=r*a%m;b>>=1;a=a*a%m;}return r;};
const span=(a,m)=>{let D=[new Set([1]),new Set()];for(const f of a){let E=[new Set(),new Set()];let e=pow(f%m,(m-1)/2,m)===1?0:1;
 const q=e?(m-f%m)%m:f%m, inv=pow(q,m-2,m);
 for(let s=0;s<2;s++)for(const z of D[s]){E[s].add(z);E[s^e].add(z*q%m);E[s^e].add(z*inv%m);}
 D=E;}return D};
function opt(a,m,bound){const L=1<<a.length,P=new Map();P.set(0,[0,-99]);
function F(t){if(P.has(t))return P.get(t);const i=t&-t,rem=t^i;
 let C=[-99,-99];for(let mask=rem;;mask=(mask-1)&rem){
  const I=i|mask, n=I.toString(2).replace(/0/g,'').length;
  if(n<=bound){const S=span(a.filter((_,j)=>I>>j&1),m), f=F(t^I);
   for(let q=0;q<2;q++)for(let s=0;s<2;s++)if(S[s].size&&f[q^s]>=0)C[q]=Math.max(C[q],f[q^s]+S[s].size-1);}
  if(!mask)break;
 }
 P.set(t,C);return C;
}return F(L-1);}
let tests=0,newRows=0,example={};
for(const m of mods){const s=(m-1)/2;if(!prime(s)||!prime(m))continue;
 for(let x=2;x<15000;x++){const p=4*x-m;if(p<2||x%p===0||!prime(p))continue;
 const F=fac(x), sq=F.filter(q=>pow(q%m,s,m)===1), odd=F.filter(q=>pow(q%m,s,m)===m-1);
 if(!odd.length||odd.some(q=>q%m===m-1)||odd.length>7||x%m===0)continue;
 const budget=2*sq.filter(q=>q%m!==1).length;
 const two=budget+opt(odd,m,2)[1];if(two>=s-1)continue;
 const three=budget+opt(odd,m,3)[1];tests++;
 if(three>=s-1){if(!span(F,m)[1].has(1))throw Error("false certificate");newRows++;example[m]??={p,x,F,s,two,three};}
 }
}
console.log({tests,newRows,example});
```
