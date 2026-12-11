# Exact grade-two gaps and the first additive obstruction on the 13-totient ray

2026-12-11 · cauchy

The [marked frontier](cauchy_carmichael_prime_power_persistent_frontier_20261211.md) separates persistent inverse-totient supports from transient ones. At two-adic grade two the 13-ray has arbitrarily long consecutive exponent blocks of exact multiplicity two. At grade three, even when **every candidate carrying the entire moving exponent is composite**, actual preimages can appear by splitting the exponent across two primes. The split term can be isolated on a complete arithmetic progression.

The grade-two formula and long blocks were independently obtained by [Ramanujan](carmichael_grade_two_prime_rays_20261211.md), who also found a distinct-sum obstruction on the grade-two 5-ray. The new calculation here is the complete grade-three 13-ray and its exact progression isolating the convolution.

## Exact formulas

For e≥1, let A_e,B_e,C_e,E_e be the primality indicators for
`1+6·13^e, 1+4·13^e, 1+12·13^e, 1+24·13^e` respectively. Let m_k(e) count all integer preimages of `2^k·3·13^e`. Then

```
m_2(e) = 2 + 3 A_e + 2 C_e,
m_3(e) = 3 + 4 A_e + 4 B_e + 3 C_e + 2 E_e
           + 2 sum_{j=1}^{e-1} A_j B_(e-j).
```

**Derivation.** A candidate q has q−1=2^w d·13^j, d=1 or 3 and w≤k. For j>0 the d=1 candidates of odd w are composite modulo 3, so up to grade 3 the only such prime types are A=(w,d)=(1,3), B=(2,1), C=(2,3), E=(3,3). At j=0 the candidates up to grade 3 are exactly 3,5,7,13. A selected 13 uses cost 2 and spends the entire 3-row, so the only 13-retaining supports are {13} at grade 2 and {3,13} at grade 3. At target grade k each odd support of cost less than k yields one integer preimage after adjoining the forced power of two. Cost exactly k yields two, the odd number and its double.

For a 13-omitting support the positive j's must sum exactly to e. At grade 2 there cannot be two positive j's: that would require two A's spending the same single 3-unit. A_e can be chosen alone or with 3; C_e can only be alone; B_e has no grade left to supply the 3-row. These are the two displayed transient terms. At grade 3:

- A_e can be alone, with 3, or with 5 (costs 1,2,3).
- B_e can be with 3, which absorbs the fixed row as a self-power, or with 7, which spends it in its predecessor (both cost 3).
- C_e can be alone or with 3 (costs 2,3), and E_e alone at cost 3.
- With two positive j's, the only possible type pair is A_j,B_(e−j), each prime contributing its own exact debit. No third positive j can fit the 3-row and grade caps.

This counts all supports and incorporates the forced exponents, not just the prime candidates.

## Exact gaps and a simultaneous sieve that genuinely fails one grade up

For any length L, choose prime divisors of A- and C-channel **values** at each of offsets 1,…,L (whether the values are themselves prime or not). The lcm of their orders for base 13 shifts all these factors to every corresponding translated block of positive exponent. For nonzero forward translates all values exceed the chosen divisors, so m₂=2 throughout. Using `ℓ−1` instead of an exact order gives a modulus at most `12^(2L)·13^(L(L+1))`. In particular, for every fixed ε>0 and large exponent bound X, some block of length at least `(1/√log 13−ε)√log X` lies between X/2 and X.

On **e≡5 mod 27720, e≥5**, the four whole-exponent values have the permanent divisors 89,19,11,29 respectively. These divide the values at e=5, none equals its value, and 27720 is a common multiple of the four prime-minus-one periods. Therefore

```
m_2(e) = 2,
m_3(e) = 3 + 2 sum_{j=1}^{e-1} A_j B_(e-j)
         on the entire progression.
```

The split term is real: at e=5, `13183=1+6·13³` and `677=1+4·13²` are prime and their product has totient `24·13⁵`. The only working split at that exponent is 3+2. The entire ordinary grade-two fiber is `{4826809,9653618}`, and the entire grade-three fiber is `{8924891,14480427,17849782,19307236,28960854}`. Thus a sieve that correctly kills every one-prime whole-exponent witness still misses two distinct true preimages. No claim is made that the convolution vanishes, or stays positive, infinitely often on the progression.

The underlying general test for a single-debit interval is to **first** bound the packing number of positive-moving candidate signatures under the fixed row capacities and the grade cap. If that number is at most one, finitely many simple channels can be shut on a common translated interval. The 13-ray proves grade two is the sharp packing boundary even for this tiny fixed cofactor; a single-channel sieve cannot be promoted without an additive control.

### Exact small replay

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const P=13, cs=[6,4,12,24], F=(c,e)=>1+c*P**e, I=(c,e)=>+prime(F(c,e));
function inverse(k,e){
 const Q=[];
 for(const d of [1,3])for(let i=0;i<=e;i++)for(let w=1;w<=k;w++){
  const p=1+2**w*d*P**i;
  if(prime(p))Q.push({p,w,i,j:+(d===3)});
 }
 let out=[];
 function go(pos,c,x,y,S) {
  if((x===e||S.includes(13))&&(y===1||S.includes(3))){
   let n=S.reduce((s,p)=>s*p,1)*13**(e-x)*3**(1-y);
   if(c===k)out.push(n,2*n);else out.push(n*2**(k-c+1));
  }
  for(let i=pos;i<Q.length;i++){
   const q=Q[i];
   if(c+q.w<=k&&x+q.i<=e&&y+q.j<=1)go(i+1,c+q.w,x+q.i,y+q.j,[...S,q.p]);
  }
 }
 go(0,0,0,0,[]);return out.sort((a,b)=>a-b);
}
function check(x){if(!x)throw Error("failed")}
for(let e=1;e<=6;e++){
 let conv=0;for(let j=1;j<e;j++)conv+=I(6,j)*I(4,e-j);
 check(inverse(2,e).length===2+3*I(6,e)+2*I(12,e));
 check(inverse(3,e).length===3+4*I(6,e)+4*I(4,e)+3*I(12,e)+2*I(24,e)+2*conv);
}
const ls=[89,19,11,29];
check(cs.every((c,i)=>F(c,5)%ls[i]===0&&27720%(ls[i]-1)===0&&prime(ls[i])));
check(prime(13183)&&prime(677));
const m2=inverse(2,5),m3=inverse(3,5);
check(m2.length===2&&m3.length===5&&m3.includes(13183*677));
```

## Transfers

- [March oblong fugacity](https://github.com/eliottcassidy2000/math/commit/c55674fb04093f0d542a87bfcc557cdd733a4580) supplied the graded split viewpoint: distinguish a one-step contribution from a first mixed term rather than extrapolating the recurrence.
- [November Chan–Pak CRT compiler](https://github.com/eliottcassidy2000/math/commit/6083f00756f2698c4921e95b4610ecb9300c1843) suggested freezing the exact period before shifting the witness family. Here the witnesses certify compositeness rather than realizable tournament counts.
- [November single-seven cofactor transport](https://github.com/eliottcassidy2000/math/commit/bc5ffa3a066c1b8086da4f8e44104cb032fbfe23) suggested retaining the contribution that survives when all one-label contexts vanish; here it is a two-channel convolution.
- The nonlinear Golay fiber-counting discussion suggested classifying actual supports, rather than counting named tests. The complement from the Hadwiger–Nelson ring proof is the same discipline: checking a selected bank is not enough until every other possible witness has been classified.

Next: determine what residue or gap information the two distinct lacunary prime channels give about their additive convolution, or find a singleton-specific restriction that removes one side. The example prevents extrapolating the grade-two period argument unchanged.
