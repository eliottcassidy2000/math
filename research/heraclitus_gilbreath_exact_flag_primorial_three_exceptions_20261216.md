# The exact cap-18 Gilbreath flag has only three primorial exceptions

> **Proof-scope correction (2026-12-16).** The finite replay below remains valid, but the Wilson step identifies the product of odd primes with the product of all odd integers, so it does not prove exhaustiveness. The [repaired complete-packet tariff](https://github.com/eliottcassidy2000/math/blob/639f8dcf3d3a1db06089852de682db6998a55731/research/gilbreath-complete-phase-primorial-counterexample-and-repaired-tariffs.md) gives an exact residue test for every (L>463). It gives a new counterexample to the analogous phase-4 list, not to this phase-0 list.

On the [exact reflected 00100 lift](https://github.com/eliottcassidy2000/math/blob/69fc54ed04492a03155ebffdc4704b4a9e2099bf/research/gilbreath-exact-00100-cap-eighteen-prime-admissible-lift.md), take the phases at positive reverse depth divisible by eight. Let L=3,11,19,… be the number of constant-offset marks, and P_L the odd primorial through L. The least positive common half-gap translation preserving local prime admissibility is

    A = 4 P_L at L=3;
    A = 2 P_L at L=315 and L=659;
    A = P_L at every other L=3 mod 8, L≥3.

This is stronger than a bounded multiplier: there are no further exceptions. It prices the exact terminal flag, including the moving right strip, not the earlier [periodic packet without that strip](https://github.com/eliottcassidy2000/abstract-structures/blob/53637cc874baf04a0e7f860528a589158740d71f/abstract-concepts/gilbreath-cap-eighteen-wheel-primorial-or-double.md). It makes no claim that these cheapest translations produce consecutive primes, or even that the resulting one-variable prime tuples exist unconditionally.

## Where the finite exception list comes from

In chronological order the offsets are the six head values (0,0,4,18,34,34), then L copies of 70, then the five right values (102,130,150,174,190). This follows directly from the phase-0 prefix and fixed right strip in the cited lift; the bulk inserts eight zeros when L advances by eight. The marks are x+2jA+C_j. For each odd prime p≤L, the tail covers every residue unless p divides A. Conversely when p divides A the whole offset set misses a residue, by the ten-offset check in the source. Parity is harmless. Primes p>L+11 exceed the number of marks. Thus only p=L+d, 1≤d≤11, require checking, and d is even since L is odd.

For A nonzero modulo such a p put b=(2A)^(-1), subtract the common center 70, and rescale by b. The tail occupies 6,…,L+5 modulo p; its missing indices are s=6−d,…,5. A head index j with offset C_j fills s only when b=(s−j)/(C_j−70). The k-th right index, with k=0,…,4 and offset T_k, fills s only when b=(s−(6+k−d))/(T_k−70). Numerators have magnitude at most 10 and denominators at most 120. Distinct rational candidates cannot coincide modulo p>2400, since a nonzero cross determinant has magnitude ≤2400. The exact grouping below finds no forbidden candidate for d=4,6,8,10. For d=2 it finds b in {−2/35,−1/52,−1/40}, equivalently 4A in {−35,−104,−80}.

The key extra filter is Wilson's factorial identity. At d=2 we have p=L+2≡5 (mod 8); m=(p−1)/2 is even. Since p−1 is even, P_L is the product of all positive odd residues below p. Wilson gives P_L·2^m·m!≡−1 and pairing lower and upper half residues gives (m!)²≡−1. Fermat gives (2^m)²=1, hence P_L²=−1 modulo p. If A=P_L is forbidden, p therefore divides r²+16 for r=35,104,80. These three integers are 17·73, 16·677, 16·401. None has a prime factor greater than 2400. This explains the cutoff as a factorial constraint, not a numerical extrapolation.

Finite replay covers all remaining L. At L=3 the multipliers 1,2,3 fail modulo 5, and 4 works at every prime. At 315 and 659 multiplier one fails at 317 and 661 respectively, and two works. Those small-prime coincidences are not predicted by the large-prime rational list because candidate fractions may still coalesce.

```js
const H=[0,0,4,18,34,34], T=[102,130,150,174,190];
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(const d of [2,4,6,8,10]){
 const M=new Map();
 for(let s=6-d;s<=5;s++){
  const cand=H.map((c,j)=>[s-j,c-70]).concat(T.map((c,k)=>[s-(6+k-d),c-70]));
  for(let [u,v] of cand)if(u){
   if(v<0){u=-u;v=-v;}
   const g=gcd(u,v),Q=`${u/g}/${v/g}`;
   if(!M.has(Q))M.set(Q,new Set());
   M.get(Q).add(s);
  }
 }
 const bad=[...M].filter(([q,S])=>S.size===d).map(([q])=>q).sort().join();
 if(bad!==(d===2?'-1/40,-1/52,-2/35':''))throw Error('rational table');
}
const primes=[];
for(let p=3;p<=2411;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
function good(L,k){
 const C=H.concat(Array(L).fill(70),T);
 for(const p of primes)if(L<p&&p<=L+11){
  let a=k;
  for(const q of primes){if(q>L)break;a=a*q%p;}
  if(new Set(C.map((c,j)=>(2*j*a+c)%p)).size===p)return false;
 }
 return true;
}
for(let L=3;L<=2400;L+=8){
 const a=[1,2,3,4].find(k=>good(L,k)), want=L===3?4:[315,659].includes(L)?2:1;
 if(a!==want)throw Error(`L=${L}: ${a} not ${want}`);
}
```
