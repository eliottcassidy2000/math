# The 182-halving norm rung: 163 ramifies, with a signed Heegner comparison

**PROVED** local transfer and sign conditions, not a norm solution or a Collatz exclusion. The [146-halving exclusion](https://github.com/eliottcassidy2000/math/blob/bf97969931c7abd0dc69551aebf06e3e9e23827e/research/riemann-collatz-146-four-wrong-norm-signs.md) uses four principal generators whose norm sign is wrong. On the next rung c=182, consider the same formulas C=2^c, D_c=(C+3)/7, N_c=(47C+253)/63. The nature of the sign test changes: no generator or integral element of norm **−N_c** can exist in this field. This does not rule out **+N_c**.

## Ramification forces the positive sign if a generator exists

For any prime p≠2,3,7 dividing D_c, reduction gives
```
63 N_c ≡ 112 (mod p),  N_c ≡ (4/3)² (mod p).
```
If p≡3 mod 4 and v_p(D_c) is odd, the quadratic field is ramified at p. Over Q_p, a unit which is a norm from this ramified quadratic field must reduce to a square; this also follows directly by conjugation acting trivially on the residue field of the maximal order. Thus −N_c and −1 are impossible norms (and N_c is a local unit). The wrong-sign mechanism from c=146 cannot carry over at such a prime: a principal norm-N_c ideal, if found, can have only the positive norm sign. Principality and the marked pins remain separate questions.

At c=182, D_c mod 163² is 8476=52·163. Modulo 163, N_c≡38=53², and −38 is nonsquare. Thus the sign is already fixed without computing a fundamental unit or fully factoring D_c. Separately the small factor 5003 of N_c splits, with D_c≡319 and roots ±704 mod 5003. These are local data only, not a complete ideal target list.

## Exact comparison with the archived discriminant −163

The earlier [Ramanujan / trivial Collatz CM archive](https://github.com/eliottcassidy2000/math/blob/235b911a2a73cb7f7ad7cedcd96587b1ee6fdd11/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md) uses Q(sqrt(−163)), not this real norm field. Their global fields are different. But their completed quadratic fields agree at **both** 2 and 163:

- At 2, D_c≡5 mod 8 for c=182, and −163≡5 mod 8. The quotient of these odd units is 1 mod 8, hence a 2-adic square.
- At 163, the quotient D_c/(−163) is a unit congruent to −52, which is 33² mod 163. Hensel lifting makes it a square in Q_163.

This identifies two local square classes, not the CM invariant or global unit group. At the real place the completions of the two quadratic fields differ.

The comparison is not a single numerical accident. The order of 2 mod 163 is 162 (its 81st and 54th powers are not 1), and mod 163²
```
2^182 = 6191,   2^162 = 10922 = 1+67·163.
```
For c=182+162t, t≥0, binomial expansion gives D_c/163≡52(1−t) mod 163. For t not congruent to 1, the 163-valuation is exactly one and the sign condition above applies. The local match to Q(sqrt(−163)) at 163 occurs exactly when 1−t is a nonzero square mod 163 among these phases; the match at 2 always holds. When t≡1 there is an extra valuation and this first-order test is silent. If a separate sieve demands c≡2 mod 36, take the even t subsequence before using the result.

```js
const p=163n,q=5003n,C=1n<<182n,D=(C+3n)/7n,N=(47n*C+253n)/63n;
const pow=(a,n,m)=>{let r=1n;a%=m;for(;n;n>>=1n,a=a*a%m)if(n&1n)r=r*a%m;return r;};
if(D%(p*p)!==52n*p||N%p!==38n||(53n*53n)%p!==38n||pow(p-38n,81n,p)!==p-1n)throw Error("ramified sign");
if(N%q||D%q!==319n||704n*704n%q!==319n)throw Error("small split factor");
if(33n*33n%p!==p-52n||D%8n!==5n||pow(2n,162n,p)!==1n||pow(2n,81n,p)===1n||pow(2n,54n,p)===1n)throw Error("orders");
if(C%(p*p)!==6191n||pow(2n,162n,p*p)!==10922n)throw Error("lift");
for(let t=0n;t<p;t++){
 const d=((C*pow(10922n,t,p*p)+3n)% (p*p))/p;
 if((d*pow(7n,161n,p)-(52n*(1n-t)))%p)throw Error(t);
}
```
