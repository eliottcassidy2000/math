# Exact odd-composite apex support: divide by the interior gcd, keep both endpoint signs

The [shared composite strip construction](https://github.com/eliottcassidy2000/math/blob/8c4ba32ba95d9188a6a8465afd8f91b8e56bc5b9/research/gilbreath_shared_composite_fold_strip_linear_depth_20261214.md) proves full support when every prime has an interior witness. If some primes or digits are missing in the interior, the answer is still exact: take a smaller quotient for the interior and retain one pair of **physical** endpoint signs across all remaining primes.

**Theorem.** Let d₀,…,d_(r−1) be the signed increments of a top gap word, r≥3, and m odd. Write a=d₀, b=d_(r−1), let g=gcd(m,d₁,…,d_(r−2)), and q=m/g. If q=1 there is no further depth requirement. For a nontrivial prime power q, require r≥q. For a composite q with at least two prime factors, it suffices that r−2≥W(q) in the shared strip construction; in particular r−2≥6q is sufficient. Then the **exact** set of apex residues on arbitrary positive integer lifts of the fixed top residues is
`{ x mod m : x mod g belongs to {a+b,a−b,−a+b,−a−b} mod g }.`

Consequently its cardinality is q times 1, 2, 3 or 4. The multiplier is 1 if both endpoint classes vanish mod g; 2 if exactly one vanishes; 3 if both are nonzero but equal up to sign; and 4 otherwise. Zero is attainable exactly when a≡±b mod g. In particular, even when all prime-power projections appear individually feasible, one must test the **same** two signed endpoint terms in the quotient g. The depth requirement depends on q, not m, so many odd digits can be carried without lengthening the strip.

## Proof

Work in the [two-boundary signed recurrence](https://github.com/eliottcassidy2000/math/blob/4d16c93169bad573883f493da4480dbfa0554c62/research/weil_gilbreath_odd_prime_power_valuation_layer_apex_support_20261214.md): freeze the inner signs. The exact linear signed read at the apex is a sum of the initial extremes and the inner forcing values seen at the two boundaries, all with mutually independent signs. Independence follows by inverting the successive suffix products of the outer sign controls. Conversely, varying the frozen inner strip together with these free boundary signs describes all symbolic chambers. The strict-chamber scaling in the cited odd-modulus work makes all such choices possible on arbitrary positive lifts of the given residues.

Modulo m, every forcing value is a multiple of g, since the original interior entries are, and the strip consists only of signed differences. This proves the necessary endpoint congruence. The interior may now be divided by g alone and worked modulo q; there is no requirement to divide either endpoint. By maximality of g, for every prime dividing q at least one normalized interior entry is nonzero modulo that prime. If q has multiple distinct primes, run the shared-strip stage construction on these normalized interior entries. Its last-stabilizer counting argument uses solely the forcing observations, not the endpoints: the scheduled nonzero terms already fill every quotient used there. Thus the achievable forcing sum is all of Z/q. If q is a prime power, freeze the minimum-valuation-preserving inner strip and use just one interior unit. Its two boundary OR fronts together contribute at least r−1 unit forcing terms, omitting both endpoints, by the counts in the cited two-boundary lemma. Sequential addition of signed units increases the size of any proper sumset in Z/q: equality of the two translates would yield a period 2u generating the full cyclic group. Hence r−1≥q−1 supplies every residue. For q=1 the forcing sum is zero in its trivial quotient. In all cases realize the chosen strip modulo m with the same signs, scale the forcing sum back by g, and leave the two original endpoint controls independent. This realizes exactly every congruence listed.

Finally the four candidate endpoint sums can collide only through 2a=0, 2b=0, or 2(a±b)=0 in Z/g, and 2 is invertible. This proves the counts, with no coprimality assumption on g and q. The conclusion is stronger than independent CRT support or an all-sign square criterion, but still concerns arbitrary lifts, not frequencies and not the actual prime fold.

## Actual consecutive-prime fixture

Modulo 9 the first fixture found by the following deterministic sieve uses the 14 actual consecutive primes 2,339,039 through 2,339,287. Its increments are (23,−18,−3,3,0,−3,18,−15,9,3,−15,9). Thus g=3, q=3. Exactly one endpoint is nonzero mod 3, so the arbitrary lifts reach exactly {1,2,4,5,7,8} mod 9; the actual integer apex is 1.

```js
function fixture(L=10000000){
const sieve=new Uint8Array((L>>1)+1),p=[];
for(let j=3;j*j<=L;j+=2)if(!sieve[j>>1])for(let u=j*j;u<=L;u+=j*2)sieve[u>>1]=1;
const md=(x,m)=>(x%m+m)%m;
for(let j=3;j<=L;j+=2)if(!sieve[j>>1]){
 p.push(j);if(p.length<14)continue;
 const w=p.slice(-14),h=w.slice(1).map((u,i)=>(u-w[i])/2),d=h.slice(1).map((u,i)=>u-h[i]);
 if(d.slice(1,-1).some(x=>x%3)||d.slice(1,-1).every(x=>x%9===0))continue;
 if([d[0],d.at(-1)].filter(x=>x%3).length!==1)continue;
 let row=h;while(row.length>1)row=row.slice(1).map((u,i)=>Math.abs(u-row[i]));
 let residues=[];for(let x=0;x<9;x++)if([-1,1].some(a=>[-1,1].some(b=>md(x-a*d[0]-b*d.at(-1),3)===0)))residues.push(x);
 return {w,d,residues,actual:row[0]};
}
throw Error("no fixture");
}
const a=fixture(2400000);
if(a.w[0]!==2339039||a.w.at(-1)!==2339287||String(a.residues)!=="1,2,4,5,7,8"||a.actual!==1)throw Error(JSON.stringify(a));
```
