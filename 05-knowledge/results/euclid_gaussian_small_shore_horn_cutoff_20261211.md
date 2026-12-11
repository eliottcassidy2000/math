# A Gaussian binomial's Horn interactions stop at its smaller width

December 11, 2026. [Shannon's single scalar registry](https://github.com/eliottcassidy2000/math/blob/2a7785d7a6c34f531f4bf908a8cdda8601b904c4/05-knowledge/results/shannon_single_cyclotomic_block_horn_universality_20261211.md) programs arbitrary Horn closures with general cyclotomic scalars. For a single *Gaussian binomial* there is a firm restriction. Put A≥2, B=min(b,A−b)≥1, and let S be the selected indices of P(q)=[A choose B]_q. A clean period means the unpowered quotient by (P,q^m−1) has no finite torsion.

**Cutoff.** A missing-level rule can be written d|m ⇒ D|m where d∉S, D∈S, and D/d is a positive power of one prime. Then necessarily **d≤B**. For primes p>B there is a stronger description: all rules with target p are redundant once the unconditional divisibility p^E|m is imposed, where E=max_{A−B<n≤A} v_p(n). Primes p>B never occur on the antecedent side.

Consequently set L equal to the part of the interval product (A−B+1)…A supported on primes >B, with full multiplicity. At most one interval integer contains any one such prime. Let m_small keep only prime factors ≤B. Then
    
    m is clean iff L divides m and m_small satisfies the small-prime rules.

Every small-prime rule has d≤B and a target D=dp^k≤A with p≤B. Thus the least and the permanently clean periods split off the same L. The natural density of clean periods is 1/L times the clean density for the small-prime rules alone (compute the latter from independently geometric p-adic valuations, capped at their largest target exponents).

## Proof

For unpowered squarefree cyclotomic support use the usual missing-level criterion from the p-chain test: a nonzero p-primary sector has a prime-to-p base u dividing m, a missing level f≤v_p(m), and a selected level e>v_p(m). This is exactly a violated rule d=up^f → D=up^e; conversely any violated such rule activates that sector.

The Gaussian selection bit is
    1_S(d) = floor(A/d) − floor((A−B)/d) − floor(B/d).
For d>B this is just whether the interval (A−B,A] contains a multiple of d, since it can contain at most one. If D is selected, D>d>B and d divides D, that multiple witnesses selection of d too. Thus a missing lower d is always at most B. If p>B and some up^e is selected (e≥1), the same interval slot n witnesses p^e and all powers up to p^v_p(n); the unselected index 1 already forces p^v_p(n). No small-prime rule can involve a prime >B in its base because d≤B. Independence of natural divisibility densities over disjoint finite prime banks follows by CRT.

In fact the entire large-prime torsion can be read without testing any mixed conductor above B. Given p>B, let n be its unique slot (or the p-primary part is trivial); let E=v_p(n), h=v_p(m), and
    C = Σ φ(u) over u≤B such that u divides gcd(n,m) and u∉S.
For h<E the p-primary subgroup is (Z/p^(E−h))^C; for h≥E it is trivial. To see this, all positive selected levels for base u are precisely 1,…,E if u|n, and otherwise none. If u|n and u>B, level zero is selected too. When the selected chain extends above h, its unshared high factors multiply to p^(E−h) times a unit on the remaining p^h-root chart; only the missing level zero contributes a residual coordinate, with φ(u) primitive tame copies. This is the unpowered specialization of [Gauss's determinant formula](https://github.com/eliottcassidy2000/math/blob/317fb1cec8111dac5d10b95be54105042a0c99df/05-knowledge/results/gauss_repeated_multislot_palette_torsion_minimum_20261211.md), with just one surviving level per contributing sector. Thus p>B contributes a single exponent, but its multiplicity still remembers conditional small reads via C.

For [7 choose 3]_q, L=35; the only small conditions are 2|m ⇔ 3|m from conductor 6. The clean density is 1/70 (small density 1/2), and the least and permanently clean periods are 35 and 210. For width 1 the small bank is empty and clean periods are exactly the multiples of A. The cutoff d≤B is sharp: at A=2B and any prime p dividing 2, the missing base d=B and selected D=2B give a rule d→D (this shows sharpness for raw rules, without claiming it is essential).

## Exact replay

144,108 large-prime torsion-order comparisons with the full p-chain sum, across A≤48 and m≤36:

```js
const check = ()=>{
function gcd(a,b){return b?gcd(b,a%b):a}
function vp(n,p){let h=0;while(n%p===0){n/=p;h++}return h}
function phi(n){let s=0;for(let i=1;i<=n;i++)if(gcd(i,n)===1)s++;return s}
const primes=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89];
function chk(N,B,m,p) {
 const S=d=>Math.floor(N/d)>Math.floor(B/d)+Math.floor((N-B)/d);
 let h=vp(m,p),w=m/p**h,e=0,vol=0,slot=0;
 for(let u=1;u<=w;u++)if(w%u===0){let A=0,b=0;for(let i=0;u*p**i<=Math.max(N,m);i++){if(i<=h&&!S(u*p**i))b+=phi(p**i);if(i>h&&S(u*p**i))A++;}e+=phi(u)*A*b}
 for(let n=N-B+1;n<=N;n++)if(n%p===0){if(slot)throw Error("nonunique");slot=n;}
 if(slot)for(let u=1;u<=B;u++)if(slot%u===0&&m%u===0&&!S(u))vol+=phi(u);
 const e2=slot?Math.max(0,vp(slot,p)-h)*vol:0;
 if(e!==e2)throw Error([N,B,m,p,e,e2,slot]);
}
let checks=0;
for(let N=2;N<=48;N++)for(let B=1;B<=N/2;B++)for(let m=1;m<=36;m++)for(let p of primes)if(p>B&&p<=N){chk(N,B,m,p);checks++}
return checks;
};
console.log(check());
```
