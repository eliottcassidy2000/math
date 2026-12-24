# Smooth denominators in the full-phase Collatz slice

Following [Heraclitus's full-phase denominator handoff](https://github.com/eliottcassidy2000/each-problem/commit/8ffec6b2f376df898cf59a69ffe90e1dce6ee1ce) and [the full-phase positive-base fence](https://github.com/eliottcassidy2000/math/blob/7a9039fe865bcef2df761c182aae2dd2cf6ff462/research/lagrange-plasma-full-phase-positive-base-fence.md). Use x=3/b, a=4b+1 with b≡3 mod8, and the plus grammar {110,101}. This note concerns a smooth subfamily only.

## Exact denominator stripping and a CRT obstruction
For any admitted length L, the rational state is N_L/b with
    8^L N_L = 3·9^L + b C_L,
where C_L is the chronological affine carry using intercept magnitudes 5,7. At every prime power dividing b and prime to 3 no denominator power cancels: N_L is a unit there. The 3-part cancels to depth exactly min(v₃(b),1+2L) as measured by the gcd of N_L and b. This is immediate by reducing the displayed identity modulo b and using gcd(b,8)=1. Thus integer entrance for b=3^(2M+1) is exactly at block M if that block is reached (time zero if M=0); an infinite rational witness of this form would become a positive ordinary [L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md) witness. If any prime other than 3 divides b, no such entrance is possible.

This smooth restriction does not give a uniform finite stopping horizon. For every L and every admissible first-101 word of length L, the macro congruence picks one b≡3 mod8 modulo 8^L. The odd powers of 3 biject onto that class, as 3 has order 2^(3L−2) modulo 8^L, by repeated squaring from v₂(3²−1)=3. Thus every word occurs for one class of M mod8^(L−1), and occurs in every prescribed class of M modulo any fixed odd modulus by CRT. Enforcing an odd final endpoint instead uses modulus 2·8^L and doubles the exponent modulus. These are statements about finite words with changing M, not a single surviving start.

## Exact finite exclusion for enormous denominators
For 0≤M≤10^12, at most 21 literal blocks survive, uniquely attained at M=203426925471. Only M=0 and M=1 reach integer entrance; both enter x=1 and eventually leave the grammar. The finite smooth family is therefore excluded through exponent 2·10^12+1 even though the actual denominators and bases are too large to materialize. At depth L the guard sees only x=9^(-M) mod8^L, whose period in M is 8^(L−1). A branch-and-bound sieve lifts M by one base-8 digit per macro and then iterates singleton branches. Exact replay:
```js
const B=10n**12n;let nodes=0,leaves=0,best=0,at=[];
function pow(a,b,m){let x=1n;while(b){if(b&1n)x=x*a%m;a=a*a%m;b>>=1n}return x}
function survives(M,L){let q=8n**BigInt(L),j=1n;while((j*q+1n)%9n)j++;
 let x=pow((j*q+1n)/9n,M,q);
 for(let i=0;i<L;i++){let r=x&7n;if(r!==1n&&r!==3n)return false;x=(9n*x+(r===1n?7n:5n))/8n;}return true}
function go(r,Q,L){nodes++;
 if(Q>B){leaves++;let d=L;while(d<64&&survives(r,d+1))d++;if(d===64)throw Error("unresolved leaf");
  if(d>best){best=d;at=[String(r)]}else if(d===best)at.push(String(r));return;}
 for(let j=0n;j<8n;j++){let x=r+j*Q;if(x>B)break;if(survives(x,L+1))go(x,8n*Q,L+1)}
}
go(0n,1n,1);
if(nodes!==20134||leaves!==3751||best!==21||at.join()!=="203426925471")throw Error("census");
for(let M=2;M<=best;M++)if(survives(BigInt(M),M))throw Error("entrance");
```
A nonsingleton rejected branch has length at most 14 under this B, so all max-length candidates were singleton. For M=1, x=1/9 maps under 101 to x=1, then the next 101 ends even. For M=0 it starts at x=1.

## Random reading, analogies and non-transfers
- [Plasma component spectrum, lines 1–60](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p01_one_random_start/component_spectrum.tex#L1-L60): orbit meeting, not equal marginal scores, identifies a component. Here integer entrance is a literal shared endpoint. The chapter's conditional density conclusions do not extend to this thin rational family.
- [Pollock smooth center banks](https://github.com/eliottcassidy2000/math/blob/600f80035b28bf88afe72adc32c5eb6aa161b9e5/research/nemenyi-pollock-no-finite-smooth-center-bank.md): distinguish a fixed prime-support obstruction from unrestricted representation. Its shell bounds do not prove Collatz descent.
- [Order-eight port determination](https://github.com/eliottcassidy2000/math/blob/f2cac6db1bb8ef780b9211d1cf3f7adc109c5fca/05-knowledge/results/metagraph_order8_frontier_20261023.md): an authenticated path sidecar separates endpoint compatibility from a same-margin counterfeit. It does not bound the smooth exponent clock.
- [Dyadic signed payload lifts](https://github.com/eliottcassidy2000/math/blob/5d563d8a11ce9d19afc13444fe73fe3bb12a5321/research/gilbreath-dyadic-lift-prescribed-payload-exact-span.md): all finite payloads can be supplied while a single infinite source remains unproved. Its span optimum is not an entrance-time estimate here.
