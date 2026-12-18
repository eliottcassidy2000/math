# Every rational phase has a wheel-admissible physical lift

[Euler's physical-lift chart](https://github.com/eliottcassidy2000/math/blob/99e955d751178f213a02de54e8576a05da7eca59/research/gilbreath-rational-phase-physical-lift-congruences.md) leaves a wheel eligibility test. For mask 23 it can be solved exactly, even when the decoded phase D=a/b is specified in advance. Let a≠0, b>0, gcd(a,b)=1, and define the finite bad bank B_D to consist of primes p≥7 not dividing b for which the five-shift wheel has no permitted starts at residue a/b. Then the minimum possible drift of a positive even, distinct-height, all-prime-wheel admissible lift is
```
h_min = b · lcm(30/gcd(30,b), 6/gcd(6,|a|), ∏_(p in B_D) p).
```
In particular every rational phase other than zero is achievable. This is wheel admissibility of every finite prefix, not actual occurrence of consecutive prime runs.

**Necessary and sufficient conditions.** Write h=bj and gap difference δ=aj. With S=U+V, require
```
30 | h,     6 | δ,     S ≥ |δ|+4,     S ≡ δ (mod 4),
rad_odd(h) | S,        B_D ⊂ {primes dividing h}.
```
Then U=(S−δ)/2 and V=(S+δ)/2. The mod-3 and mod-5 exclusions for nonzero drift force 30|h. At a prime p|h, block starts force p|4S or they fill the field. For odd p with p|S the within-block offsets are −(δ/2)(r−2s_r), where r−2s_r takes exactly the four integer values 0,−1,−2,−3. Hence every such p≥5 passes, and p=3 passes iff 3|δ. The even gaps give the p=2 condition automatically. At p∤h the normalized discriminant test depends only on a/b, so exactly the primes of B_D need to be moved from the quadratic to the flat regime. This proves necessity and sufficiency. At the minimum j given by the formula, S can always be chosen in the stated progression, by CRT between the odd radical and 4. The least S in that progression above |δ|+3 gives the least peak for that drift and that specific phase.

For mask 232 use the same test with effective phase −a/b. Equivalently one can use only mask 23 and permit both signs of δ. The mod-7 audit in the [fixed-drift study](https://github.com/eliottcassidy2000/math/blob/40dede8d8ebe570be823566234213c7b89c8869d/research/gilbreath-affine-drift30-global-initial-height.md) does not by itself exclude other phase masks once the drift is a multiple of 7. The frontier below is therefore for this mask pair only.

**Finite universal bad bank.** Only the following 31 primes can occur in B_D, including when a/b is zero modulo p:
```
7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,
101,103,107,113,127,131,149,157,173,277
```
The [five-shift Weil tail](https://github.com/eliottcassidy2000/math/blob/de107f674a8db230dfd0d36925706fe35b077cee/research/gilbreath-affine-mask23-minimum-normalized-height.md) excludes all primes above 4096 from B_D. Reuse the finite replay of the [66-digit minimum](https://github.com/eliottcassidy2000/math/blob/83e4bcd4197e318407038fefe14c54724bdce2ee/research/gilbreath-minimal-smooth-drift-at-height-18.md), but loop through D=0,...,p−1 and keep a prime when any of those residues fails. Checking D=0 like every other input is important; it fails at exactly 7,11,13,17,19,23,31,101. The full W then carries T[0] as well as T[1],...,T[p−1].

**New intermediate frontier.** Through drift one million, the nondominated (drift, largest initial gap) points in this mask pair are precisely
```
h       peak    U       V
30      523272  18      523272
60      127620  30      127620
240     180     180     30
```
The last row has D=−5/8. Its bad bank is empty. The formula gives minimum drift 240 for this phase and the first admissible S congruent to δ=−150 mod 4 and divisible by 15 is 210. In an independent direct replay all three rows passed all prime wheels through 4096.

To reproduce the frontier after building W with the true T[0] and the nontrivial-prime bank above, let pow be the modular exponentiation routine from the cited replay:
```js
const M=1000000,rad=new Uint32Array(M+1).fill(1);
for(let p=3;p<=M;p+=2)if(rad[p]===1)for(let x=p;x<=M;x+=p)rad[x]*=p;
let best=523273; const out=[];
for(let h=30;h<=M;h+=30){
 const w=rad[h], bank=W.map(([p,T])=>[p,T,h%p?pow(h%p,p-2,p):0]);
 let row=null;
 for(let d=6;d+2<best;d+=6)for(const delta of [d,-d]){
  let S=Math.ceil((d+4)/w)*w;
  while((S-delta)%4)S+=w;
  const peak=(S+d)/2;
  if(peak>=best)continue;
  if(bank.every(([p,T,iv])=>!iv||T[(delta*iv%p+p)%p])){
   best=peak;row=[h,peak,(S-delta)/2,(S+delta)/2];
  }
 }
 if(row)out.push(row);
}
if(JSON.stringify(out)!=='[[30,523272,18,523272],[60,127620,30,127620],[240,180,180,30]]')
 throw Error(out);
```
The starting bound 523273 is justified by the first row; no larger peak at a larger drift can be nondominated. The loop cuts off d only when even the naive bound d+2 rules out improvement. A mask-pair conclusion is not a proof about the actual prime-2 wall.
