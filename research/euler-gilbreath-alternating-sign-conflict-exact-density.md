# The alternating-end signed CRT obstruction has an exact density

[The opposite-sign construction](https://github.com/eliottcassidy2000/math/blob/cfb02adde503f399953b86f0d43900201b3cb4d8/research/gilbreath-alternating-mark-opposite-prime-sign-obstruction.md) shows that separate prime wheels can allow an endpoint but disagree on its sign. Here is the exact cost of forgetting that bit, conditional on a wheel-admissible alternating suffix.

Fix m≥3 and use residues (S,a) with b=S−a. Sample uniformly in the product of the odd wheel residue spaces, conditional on the 2m suffix positions omitting a residue at every prime. This is equivalently a uniform residue class for the Chinese remainder product. Positivity, a≠b, and b≥2 can always be realized by lifting the two residue coordinates independently. We count pairs of residues, not counts of different omitted residues for one pair.

* At p=3, the suffix forces S=0. The three allowed a values give one state accepting both signs and one state vetoing each sign.
* At 5≤p≤m, S=0 and both signs always survive.
* At m<p≤2m+1, put η=p−m. The number of suffix-admissible pairs is N_p=p+(p−1)(2η−1). The first term is S=0; for any nonzero S the shift A=a/S has 2η−1 admissible representatives, with no repeated representatives. If η=1 there is no veto. If η≥2, there is exactly one pair vetoing each sign, and N_p−2 accepting both. Indeed a veto requires the sole common hole at A=η−1, and S^(-1) is then fixed by the veto sign as ±(η−1). The negative extreme cannot veto. No prime locally vetoes both signs.
* No larger prime can be exhausted by the 2m+1 marked positions.

Let P be the set of odd primes from m+2 to 2m+1. Independence of CRT coordinates and inclusion-exclusion give the exact conditional probability of a global sign conflict:

    1 − (4/3) ∏_{p∈P}(1−1/N_p) + (1/3) ∏_{p∈P}(1−2/N_p).

For example m=3 gives 44/833, m=4 gives 2/111, and m=17 gives 441180532/32847403755. Also the probability lies between (2/3)(1−∏(1−1/N_p)) and that quantity plus (2/3)∑_{p<q}1/(N_p N_q): a mod-3 veto needs just one opposite intermediate veto; without it, two different primes are necessary. This clarifies which signs must survive transport, not how often the template is realized by actual consecutive primes.

## Exact replay

```js
const primes=n=>Array.from({length:n-2},(_,i)=>i+3).filter(p=>p%2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(q=>p%q));
let checked=0;
for(let m=3;m<=24;m++)for(const p of primes(2*m+2).filter(p=>p>m)){
 let eta=p-m,N=p+(p-1)*(2*eta-1),v=[0,0,0,0];
 for(let s=0;s<p;s++)for(let a=0;a<p;a++){
  let o=new Set;for(let j=0;j<m;j++){o.add(j*s%p);o.add((a+j*s)%p)}
  if(o.size===p)continue;
  let b=(s-a+p)%p,g=x=>(x+2*p)%p;
  let P=o.has(g(-b-1))||o.size<p-1,Q=o.has(g(-b+1))||o.size<p-1;
  v[(P?1:0)+(Q?2:0)]++;checked++;
 }
 const expect=eta===1?[0,0,0,N]:[0,1,1,N-2];
 if(String(v)!==String(expect))throw Error([m,p,v,expect]);
}
if(checked!==48113)throw Error(checked);
```
