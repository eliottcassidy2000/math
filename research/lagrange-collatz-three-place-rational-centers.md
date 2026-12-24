# Positive rational Collatz centers are dense in three places at once

This extends [S179's two-place construction](https://github.com/eliottcassidy2000/each-problem/commit/26b29e07d2449b402f85bc6ab004aa43bf4ba4ee). In addition to the real interval and initial dyadic cylinder, we can prescribe **any 3-adic unit cylinder**. The sum of the two precisions, not the size of either modulus, governs the logarithmic denominator budget.

Let U(x)=(3x+1)/2^v2(3x+1) act on positive rationals that are 2-adic odd units. Given any fixed real interval (u,v) in (0,infinity), odd residue r mod 2^K and unit residue y mod 3^k, there is a positive rational periodic point having all three properties, whose denominator bit length and primitive word length are O_(u,v)(K+k+1). Its odd-to-odd primitive word is contracting. Thus these rational points are dense in (0,infinity) × Z_2^× × Z_3^×. The restriction to 3-adic units is necessary: each point on a rational cycle can be expressed with denominator coprime to 6, and U sends every 3-integral x to a 3-unit. This does not construct positive integer cycles.

## A short suffix programs the ternary address

Take any positive representative of y that is a unit mod 3. Work backwards k times, sending an intermediate unit t to (2^a t−1)/3. In any four consecutive candidate values of a, two have the parity making 2^a t≡1 mod 3. Those two differ by 2, so their residues 2^a t mod 9 are different (multiplication by 4 has order three on the 1-mod-3 class); at most one is 1 mod 9. Choose the other, making the predecessor an integer, positive and a 3-unit. At the first backward step (the last forward valuation) take a from M,...,M+3. At the other steps use 1,...,4. Reverse the selected list to obtain a forward suffix s of k letters. Its affine map is S(z)=(3^k z+B_s)/2^R. By construction this sends some integer to the original y. Therefore modulo 3^k its output equals y for *every* 3-integral input.

The deposition d=B_s/2^R=S(0) can be made <u/2 at cost M=O(k+1+max(0,log(1/u))). Indeed before the last step, starting at zero the current value plus one is at most (3/2)^(k−1), since every valuation is at least 1. Thus d<3(3/2)^(k−1)/2^M. Take M sufficiently large within that linear bound. For k=0 the suffix is empty and d=0. This last valuation is large only relative to the short ordinary letters; it will be smaller than the independent central valuation.

## Glue the dyadic prefix and tune the real center

Let w have l letters, dyadic cost S and carry B, so its affine map is W(x)=(3^l x+B)/2^S. Choose w from the given dyadic cylinder as in S179: take K shortcut parity bits, use the unique parity lift ending odd, and split at successive odd contacts. This gives S=K, starting odd, with the required K-bit address. For zero precision one can use a fixed one-letter prefix. Put C=(B+2^S)/3^l; C>=1/3 and C=O(2^S).

The cycle word is
```
                 w  1^m  A  s .
```
Its total odd-step count is n=l+m+1+k. Let the total number of halvings be T=ceil(n log₂3)+j for j>=0, choosing A=T−S−m−R. Its multiplier is λ=3^n/2^T=2^(−η) with η=j+ceil(n log₂3)−n log₂3>0. The fixed point x satisfies, by composing the four affine maps,
```
 x = λ(x+C) + d − 2·3^k/2^(A+R),
 x = d + [C+d − 2^(S+m+1)/3^(l+m+1)]/(2^η−1).
```
As in S179, the numerator relative error from the last term is bounded by (2/3)^(m+1). To tune the real value, choose a strictly interior subinterval (u',v') of (u,v). For the ideal center the open η-interval is
```
  ( log₂(1+(C+d)/(v'−d)), log₂(1+(C+d)/(u'−d)) ).
```
Its length has a positive lower bound depending only on u',v': it increases with C and with d, so it suffices to take C=1/3,d=0. At least one integer phase cell contains a subinterval of fixed positive length, and its integer part j is O_(u,v)(S+1). The rotation phase ceil(n log₂3)−n log₂3 hits that interval within a bounded number of additional m steps from any starting phase. Start at an m of size O_(u,v)(S+R+1) large enough that A exceeds every other valuation and the relative error moves the ideal center by less than the fixed margin. This proves the length and denominator bounds. For fixed w,s,j, the limiting real density on each translated ideal interval is (C+d)/[ln(2)(x−d)(x+C)], by the same uniform rotation; the suffix has translated the old support endpoint to d.

For completeness, if D=2^T−3^n then the cyclic carries B_i are positive odd integers and satisfy 3 B_i+D=2^(a_i) B_(i+1) around the valuation word. This follows by rotating its affine fixed-point formula. Hence each state B_i/D has the prescribed *exact* valuation and the cycle is literal. Since the central largest valuation is unique, the word is primitive. Also gcd(D,6)=1. The prescribed prefix gives the dyadic address; the affine suffix gives the ternary address of the same center, not of a different marked site.

The cost order cannot be improved in general near a fixed integer n coprime to 6. If x=p/q in lowest terms satisfies both congruences with this n and 0<|x−n|<ε, then 2^K 3^k divides the nonzero integer p−nq, so q>2^K 3^k/ε. The two finite-place precision costs add in log denominator. This is a lower bound on rational comparison centers, not a proof that a rational itinerary shadows an integer path past its actual first mismatch.

## BigInt replay

Every odd residue through K=5 and every ternary unit through k=3, on both intervals (1,2) and (1/10,1/9): 1,612 witnesses, 211,319 exact valuations, maximum extra m of 11 over the stated construction's conservative starting m, maximum unreduced denominator bit length 281. The proof of the rotation mesh does not use these finite caps.

```js
function run(){let cases=0,steps=0,maxExtra=0,maxBits=0;
const pow=(p,k)=>BigInt(p)**BigInt(k),bits=x=>x.toString(2).length;
function affine(w){let S=0,B=0n;for(const a of w){B=3n*B+pow(2,S);S+=a;}return {S,B};}
function wpre(r,K){for(let q of [r,r+2**K]){let p=q,v=[0];for(let i=0;i<K;i++){if(i&&p%2)v.push(i);p=(p%2)?(3*p+1)/2:p/2;}if(p%2){v.push(K);return v.slice(1).map((z,i)=>z-v[i]);}}throw Error('prefix');}
function wsuf(y,k,M){let w=[],u=BigInt(y);for(let i=0;i<k;i++){let lo=i?1:M;let ok=false;for(let a=lo;a<lo+4;a++){let v=pow(2,a)*u-1n;if(v%3n===0n&&v%9n!==0n){w.unshift(a);u=v/3n;ok=true;break;}}if(!ok)throw Error('suffix');}return w;}
for(const [a,b,c,d] of [[1,1,2,1],[1,10,1,9]])for(let K=1;K<=5;K++)for(let k=1;k<=3;k++)for(let r=1;r<2**K;r+=2)for(let y=1;y<3**k;y++){if(y%3===0)continue;let w=wpre(r,K),s=wsuf(y,k,k+7),{S,B}=affine(w),{S:R,B:Bs}=affine(s),start=6*(S+R+2),found=false;
outer:for(let m=start;m<start+800;m++){let L=w.length+m+1+k,base=bits(pow(3,L));for(let j=0;j<=S+20;j++){let A=base+j-S-R-m;if(A<=Math.max(...w,...s,1))continue;let T=S+m+A+R,D=pow(2,T)-pow(3,L),Btot=pow(3,m+1+k)*(B+pow(2,S))-pow(2,S+m+1)*pow(3,k)+Bs*pow(2,S+m+A);if(Btot*BigInt(b)<=D*BigInt(a)||Btot*BigInt(d)>=D*BigInt(c))continue;
if((Btot-BigInt(r)*D)%pow(2,K)!==0n||(Btot-BigInt(y)*D)%pow(3,k)!==0n)throw Error('address');let u=Btot;for(const t of [...w,...Array(m).fill(1),A,...s]){let v=3n*u+D;if(v%pow(2,t+1)!==pow(2,t))throw Error('valuation');u=v/pow(2,t);steps++;}if(u!==Btot)throw Error('return');found=true;cases++;maxExtra=Math.max(maxExtra,m-start);maxBits=Math.max(maxBits,bits(D));break outer;}}
if(!found)throw Error('not found');}
return {cases,steps,maxExtra,maxBits};}
console.log(run());
```

## Crosswalk

- [Completed Habiro transport](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_completed_habiro_transport_20261209.md): a common global comparison has to retain compatible local data. Here the local prefix and suffix are literally placed on one valuation word, without claiming a global shtuka analogy.
- [Noisy p-ary valuation search](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_noisy_valuation_adaptive_all_primes_20261210.md): adaptively naming a local digit carries its own budget. Here the backward 3-unit choice reads one digit per step and uses only four consecutive valuation options.
- [Equal trailing ghost clocks](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_three_clocks_equal_trailing_exact_20261210.md): repeating a nominal clock can be redundant. The two residue constraints here are not redundant; the lower bound charges their product.
- [Plasma ternary_digits.tex L77–136](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/ternary_digits.tex#L77-L136) keeps the length, odd count and offset to decode a gap word. Here exact affine offset modulo 3^k is deliberately controlled, not distributed by the source's conditional character argument. Heraclitus's multi-clock observer similarly separates simultaneous local reads from pointwise trajectory existence.
