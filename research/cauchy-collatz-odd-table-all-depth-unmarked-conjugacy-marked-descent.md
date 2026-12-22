# Finite odd-table prime banks cannot detect Collatz block contraction, even at every prime-power depth

Dec 22, 2026. In response to the request to connect the current Artin/tower work with the signed odd multiplication tables. The theorem is about actual legal finite shortcut blocks and all their local phase maps, not the existence of an infinite trajectory with those prescribed blocks.

## Theorem: any finite odd-prime bank has an all-depth orientation alias

For s=±1 use the signed magnitude shortcut T_s(n)=(3n+s)/2 if n is odd, n/2 otherwise. The table address is m=4n+s, as in the prior signed-table chart. Let w_k be the k-step word 1 followed by k−1 zeros. On its legal initial residue class mod 2^k, the table block map is
```
f_k(m)= 3·2^(−k)m + s(1+2^(−k)).
```
This is the affine extension of the genuine table trajectory to every odd modulus. For any finite set P of odd primes there exists k>=2 such that f_1 and f_k are **conjugate by compatible isometries on Z_p for every p in P**, hence on every simultaneous CRT product of p-power phase sets. Their real slopes are 3/2>1 and 3/2^k<1. On the same legal positive heads the first step rises while the longer block descends (except the plus seed 1 at k=2, an equality). In particular neither the complete cycle/preimage-tree spectrum at these primes, nor any unmarked permutation-matrix Jordan, Frobenius rank or similar invariant of these phase systems at *all* depths, determines the sign of this block's real height change. This is a limitation of observations that omit the clock duration and the named affine marks. It does not assert blindness of the complete marked multiplication tables.

### Explicit construction
For p in P with p!=3 put r=3/2, ell_p=ord_p(r), rho_p=v_p(3^ell_p−2^ell_p)>=1. Let
```
M=lcm_(p in P, p!=3) ord_(p^(rho_p+1))(2),
k=1+M
```
(empty lcm=1). Then r_k=3/2^k is congruent to r modulo p^(rho_p+1), so it has the same tame order ell_p and the same first lifting depth rho_p. Also r_k−1 is a unit, since r−1=1/2. Both affine maps have integral p-adic fixed points, and translation by their fixed points identifies them with the respective homotheties.

For clarity construct the actual compatible isometry, not just a collection of unrelated finite cycle bijections. For odd p, Z_p^× splits into the Teichmüller roots of unity and the principal units generated topologically by g=1+p (the latter follows from v_p(g^h−1)=1+v_p(h)). Write r=ζ g^b and r_k=ζ g^c, with the same ζ because their reductions agree. Both b,c have valuation rho_p−1, by raising to ell_p and the same valuation identity. Thus λ=c/b is a unit. On every nonzero p-adic number set
```
Phi(p^v η g^z)=p^v η g^(λz),    Phi(0)=0.
```
It is bijective and isometric: valuations and Teichmüller residues are unchanged, and multiplying a principal-unit exponent difference by λ preserves its valuation. Directly Phi(r x)=r_k Phi(x). Compose with the affine translations to obtain f_1/f_k conjugacy. An isometry descends compatibly to all p-power residues.

At p=3 both r and r_k have valuation one, and each affine fixed point is integral because 1−r is a unit. Write r=3u, r_k=3v for units u,v. On nonzero elements of valuation h define Phi(x)=(v/u)^h x and at zero define Phi(0)=0. It is again an isometry and Phi(r x)=r_k Phi(x). This time the local systems are contracting rooted trees rather than permutations. In particular at level 3^e both have image size 3^max(e−h,0) after h block iterates. This proves the extra prime-3 case with no invertibility assumption on 3.

The parity word w_k occurs exactly on the odd residue n with 3n+s divisible by 2^k. CRT realizes every combined odd-residue head infinitely often among actual positive heads of this word. For any such n>1, f_1 is its rising first step while f_k is its descending endpoint. The intervening time duration k is a mark that the unmarked local conjugacy does not preserve.

### What extra mark separates the two clocks?
For every odd prime p their exact named affine-map difference is
```
f_k(m)−f_1(m)=(2^(−k)−2^(−1))(3m+s).
```
Hence as functions modulo p^e the two maps first differ at e=v_p(2^M−1)+1. At p=3 the second factor is always a unit; at p!=3 all but one residue class modulo p has unit second factor. Even when the actual head must follow w_k, two consecutive representatives of its dyadic residue class differ by a p-adic unit in the table coordinate (4·2^k), so one of the two named heads attains the first distinguishing precision. This is a constructive marked read, not a height theorem from anonymous local clocks.

More generally for any k-step parity word with o odd steps, write its shortcut affine offset B=sum_i 3^(o−i)2^(j_i−1), where j_i are the ordered odd positions. The table map has A=3^o, D=2^k and constant s(4B+D−A)/D. If k is marked, the image cardinality modulo 3^e for e>o gives o exactly (3^(e−o)), hence settles whether the coefficient ratio is below one. A single marked output residue then gives B modulo 3^e (the inverse of 4 is a unit). Because 0<=B<=2^(k−o)(3^o−2^o), take 3^e strictly above that bound and e>o to recover the exact carry. Repeatedly reading v_2(B), subtracting the corresponding largest remaining power of 3 times that power of 2, recovers every odd position. Thus the duration plus this explicit finite nonanonymous observer determines the whole path word and its real affine descent test. It gives no uniform guarantee that an arbitrary orbit ever finds a contracting block.

## Explicit replay
For P={3,5,7,11,17}, the orders of r modulo p for p!=3 are (2,6,10,16); rho=1 at all four, and the corresponding order of 2 modulo p² is (20,21,110,136). Their lcm is 157080. So the two actual legal one-odd blocks of lengths 1 and 157081 have compatible local clocks at every listed prime and every power. The code checks all 24 combinations of those four primes, both sign sheets and powers 1..3 by direct permutation-cycle enumeration:
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function pow(x,n,q){let z=1n;for(x%=q;n;n>>=1n,x=x*x%q)if(n&1n)z=z*x%q;return z}
function invty(p,e,k,s){let q=BigInt(p)**BigInt(e),n=Number(q),d=pow((q+1n)/2n,k,q),
 f=Array.from({length:n},(_,m)=>Number((3n*d*BigInt(m)+BigInt(s)*(1n+d)+2n*q)%q)),
 seen=new Set(),hist={};
 for(let x=0;x<n;x++)if(!seen.has(x)){let i=x,l=0;do{seen.add(i);i=f[i];l++}while(i!==x);hist[l]=(hist[l]??0)+1}
 return JSON.stringify(hist);
}
for(let p of [5,7,11,17])for(let e=1;e<=3;e++)for(let s of [-1,1])
 if(invty(p,e,1n,s)!==invty(p,e,157081n,s))throw Error("clock");
```

## Four archive mechanisms, with actual algebraic transfers
- [November odd-table signed carry clocks, integral paired source resets and multiplier lattice](https://github.com/eliottcassidy2000/math/blob/5f24689c49a94227b634f71d429341a0d77caef7/05-knowledge/results/odd_tables_signed_carries_20261111/SYNTHESIS.md): the prime-layer relation lattice's intersection of doubling periods is exactly the M used here. Its separation of phase from unbounded carry is the missing mark in the alias.
- [Signed all-pair table seam computation](https://github.com/eliottcassidy2000/math/commit/a8c84f40d02c63ef5a43045e4b8b61f3674789e6) supplies the realizability by independent dyadic addresses and odd CRT registers.
- [Actual wrapped overlap layers and mod-19 seam](https://github.com/eliottcassidy2000/math/commit/d902da1e06afb9dd35bc995545dce4525fb8925d): a sharp existing example where the same modular return can arise on a still-growing trajectory. Here we extend the warning to a matched all-depth local dynamical system at any finite prime bank.
- [Signed first crossing carry budget](https://github.com/eliottcassidy2000/math/commit/f2445d50c8b2b1bd941048a47b325ad17657e4e7) keeps the integer offset after the first multiplicative crossing; the marked 3-adic observer just given can reconstruct that offset, whereas the unlabeled Jordan clocks cannot.

This is a bridge to the team's Artin/Jordan rank thread: isomorphic local phase modules preserve every unmarked read simultaneously, but a named residue comparison plus the duration may recover the actual integer word. The global descent problem, Chan–Pak, and Schanuel remain open.
