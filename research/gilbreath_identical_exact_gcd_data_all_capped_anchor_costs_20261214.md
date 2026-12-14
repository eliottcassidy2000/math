# The exact off-diagonal gcd matrix can miss every capped anchor cost

Read [the programmable shared-factor hypergraph](https://github.com/eliottcassidy2000/abstract-structures/blob/75c1114a86e65777ef92f3daa069874128dd4b5a/abstract-concepts/gilbreath-prime-offset-hypergraph-factor-programming.md) and [the fixed-cap all-on/off construction](https://github.com/eliottcassidy2000/math/blob/2d34d82f87ad4ed45f08c035380900232b823c05/research/gilbreath_programmed_factor_columns_exact_anchor_packing_20261214.md). Keep pairwise gcds fixed, not just parity or the unweighted graph. Their missing information is the private prime factors below the storage cap.

## Finite: the same exact gap and gcd, three different answers

Use strict anchor cap 17, offsets +2,+36, and anchors allowed to be any integer 1<b<17. These are three true consecutive prime gaps, all exactly 42 and with launches 3 mod 4.

| Launch → successor | Targets | Exact gcd | Minimum |
|---|---|---:|---|
| 39251 → 39293 | 39253, 39287 | 17 | impossible |
| 45439 → 45481 | 45441, 45475 | 17 | 1, anchor 15 |
| 132547 → 132589 | 132549, 132583 | 17 | 2, anchors 3 and 11 |

The first row has no factor below 17 at either mark (both least factors are 17). In the last row the only prime factors below 17 are 3 and 11 respectively, so a common anchor would have to be at least 33. Proper gcd is automatic with these tiny anchors. Here even the literal gap, launch phase, fixed marked positions and pairwise gcd together cannot determine cost.

## Uniform in the number of labels

For each n≥2 and s≥1, one can fix a strict cap T, a prime g>T, one admissible n-column menu, and a bounded span such that each of the n+1 possible costs 1,2,...,n,+infinity is realized in every one of s successive gaps on infinitely many genuine consecutive-prime blocks. All the launches, including the last endpoint, are 3 mod 4 (hence the same zero Rule 90 half-gap input). In each gap separately every pair of distinct columns has gcd **exactly g**. The exact gcd between different gaps in the same column is not asserted fixed, nor is the infinite family's exact integer gap word fixed.

Pick n distinct odd light primes λ_v, and then T larger than their product and large enough for n distinct heavy primes h_v in (T/2,T), using the prime number theorem. Fix g>T distinct from all of them. For a cost r∈{1,...,n}, activate the heavy tag on r−1 columns and the light tag on each remaining column, exactly one affordable tag per column. For +infinity leave at least one column with no affordable tag. The global g tag is always active at every column, but is unusable. A legal integer anchor containing a heavy tag cannot contain the affordable factor of any other column, since all such factors are odd primes at least 3. There have to be r−1 separate heavy anchors and at least one light anchor. The product of the active light primes fits in one, so r is exact. For +infinity the column without any affordable factor cannot be covered.

## Prime realization with a fixed menu

Use the linked [hypergraph template](https://github.com/eliottcassidy2000/abstract-structures/blob/75c1114a86e65777ef92f3daa069874128dd4b5a/abstract-concepts/gilbreath-prime-offset-hypergraph-factor-programming.md), using an indexed list of tags (two distinct singleton tags may have identical incidence). Here is the extension allowing fixed tag primes, even small ones.

Choose the number k of launch slots as required by [Banks–Freiberg–Turnage-Butterbaugh, Theorem 1](https://arxiv.org/pdf/1311.7003) to get s+1 consecutive successes, then N=k(n+1). At each chosen tag prime q, impose that the shift 2a_v is 1 modulo q² in its incident columns, and 0 otherwise. For the global g all columns are incident; for each light and heavy tag just its own column is incident. At all *non-tag* primes ≤max(T,N), impose 2a_v≡0. Choose distinct positive a_v by CRT, also with 2a_v divisible by 4. This menu is admissible: at any tag prime its shift residues together with 0 are only {0,1}; at small non-tag primes only 0, and at primes beyond N there are too few offsets to fill the residue field.

Space the k candidate slots by a common multiple of these moduli, greater than the last marked shift. The common translate at an active q is q−1 mod q² and at an inactive q is 1 mod q². Thus launches are units even at small tag primes, and exactly the intended targets have q-valuation one. At every other prime up through the padded width, including all remaining primes below T, forbid the residues of the translated launch and target labels. At small non-tags they all have one phase; at primes >N there are at most N residues. The launch is 3 mod 4. Forcing all odd off-slot positions inside the block composite by fresh private primes larger than the width does not touch any launch, because every nonzero offset difference is smaller than the corresponding private prime.

The coefficient of the launch tuple is the product of the CRT moduli; each constant term is coprime to it by construction. The constants form an admissible tuple: at primes dividing the coefficient their residues are all nonzero, and at all other primes there are fewer slots than residues. Apply the consecutive-prime theorem. Every chosen launch has its marked positions strictly before the next chosen launch, since the marked shifts are shorter than the slot spacing. All the non-slot composites become genuinely composite for large translates. A common prime of two marked targets within one gap divides their nonzero difference, hence cannot exceed the padded width. The only tag incident to both columns is the fixed g; every possible remaining divisor up to the width was excluded. Therefore the *numeric* gcd is g. The only possible factors below T are the prescribed active light/heavy tags, which is the promised optimality datum.

The proof does not treat a product sharing g with both marks as an unavailable gcd for arbitrary caps: exclusion depends on the same fixed strictly smaller cap. It does not determine live fold marks. The distinction is closely related to the [endpoint closing board’s triple switch hole](https://github.com/eliottcassidy2000/math/blob/3fdc1b273c0e8fc3e448471e1d9f8e39316a2c50/research/chanpak_closing_rotation_fractional_hole_order_six_20261214.md): in both cases an exact pairwise carrier loses information needed for a global witness, but here the missing information is singleton valuation rather than a cubic switch.

```js
const p=[39251,45439,132547], goal=[Infinity,1,2];
const prime=n=>n>=2&&!Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).some(d=>n%d===0);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
p.forEach((x,i)=>{
 const a=x+2,b=x+36;
 const primes=Array.from({length:43},(_,j)=>x+j).filter(prime);
 if(String(primes)!==String([x,x+42])||x%4!==3||gcd(a,b)!==17)throw Error("fixture");
 const options=Array.from({length:15},(_,j)=>j+2).map(t=>Number(gcd(t,a)>1)+2*Number(gcd(t,b)>1));
 const got=options.includes(3)?1:options.includes(1)&&options.includes(2)?2:Infinity;
 if(got!==goal[i])throw Error("cap");
});
```
