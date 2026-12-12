# Erdős #1209: Fermat factors can program all the discarded transient phases

December 12, 2026. **Exact obstruction to uniform transfer**, not a disproof of the [fixed-integer conjecture](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d). It asks for one integer n for which n+2^(2^k) is squarefree infinitely often. The [Haar clock theorem](erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md) gives the right time density almost surely on a product of square residue rings. Its exceptional points cannot be removed by a stronger conclusion about the stationary clocks: those clocks can say density one while *every* actual time fails.

Let X_k=2^(2^k), k≥1. Work in the shift product with N≡1 mod 4 and arbitrary N_p mod p² for odd primes. The actual hit at p is N_p+X_k≡0 mod p². The stationary hit at p uses the periodically extended eventual orbit of X_k mod p².

## Arbitrary time patterns above a finite prime head

Fix any finite prime set P and prescribed residues there. Let H be the exact set of times surviving these **actual** head tests and D_P the density of the stationary head. For every B⊆H, and every real cutoff Y, there is an extension N with all three properties:

1. Its exact actual survival set is H∖B.
2. No prime outside P has any stationary hit. In particular its stationary density is exactly D_P.
3. Every extra hit uses a fresh odd prime p>Y outside P, and that prime hits at exactly one actual time.

In particular an empty head and B=ℕ≥1 gives actual density zero, stationary density one, and no finite-prime eventual cover. Choosing B differently gives every possible actual time pattern with the same stationary density one. For a head with D_P>0 the construction gives a closed Cantor family in that one cylinder, allowing every actual limiting density in [0,D_P], and time patterns without density.

## One preperiod port per time

Write F_h=X_h+1. Every F_h has a prime divisor and the F_h are pairwise coprime, by ∏_{i<h}F_i=F_h−2; this uses no conjecture about further Fermat primes. If p divides F_h, then 2^(2^h)≡−1 mod p and ord_p(2)=2^(h+1). For any k≤h, equality X_ℓ≡X_k mod p requires 2^ℓ≡2^k mod 2^(h+1), hence ℓ=k. In particular X_k mod p² occurs just once and is absent from the eventual p² cycle. No lifting hypothesis is needed: reducing mod p already separates the times.

For each requested k∈B, reserve a different h≥k with every prime divisor of F_h above Y and outside P, and use one such divisor p_k. This is possible by pairwise coprimality; the h can even be reserved in advance for every k. Set N_(p_k)=−X_k mod p_k² at requested times, and use 0 modulo p² at all remaining primes outside P. The zero residue never hits because X_k is a unit. The chosen p_k kills precisely k and imposes no stationary restriction. This proves the three assertions.

For the topological claim, reserve the p_k in advance and independently give each p_k at an allowed time the two choices 0 or −X_k mod p_k². This embeds {0,1}^H as a compact subspace of the residue product; if D_P>0 then H is infinite. It has Haar measure zero, as an increasing number of independent coordinates are each allowed at most two residues. Because H differs only finitely from a periodic head, selecting a proportion ρ of its successive elements gives actual density ρD_P; alternating very long retained and deleted stretches gives no density when D_P>0. More broadly, for each fixed k actual survival is closed with empty interior: any cylinder can be extended by one new prime killing that k. So having *any* actual survivor is a meagre event in the product topology, even though [the Haar theorem](erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md) gives positive surviving density with positive probability. Category and probability give different conclusions here.

## What transfers to integers, and what does not

For any finite list of target times the construction can force their failures by an ordinary positive integer in the same prescribed cylinder, via CRT modulo 4 and the finitely many squared primes. This imposes no claim about the other integer-shift times. Consequently no estimate claiming uniform negligible transient frequency over all integer shifts and all time-window lengths can hold just by taking a sufficiently large prime cutoff: one can force every time in the window to fail using primes beyond that cutoff. The witnessing integer changes with the window.

There is an explicit size obstruction in the same-level construction. For k for which one uses p_k∣F_k, any integer n satisfying n+X_k≡0 mod p_k² must satisfy p_k∣n−1. The p_k are distinct and p_k≥2^(k+1)+1. Thus for n≥2 and any finite set J of such killed times,
```text
Σ_{k∈J}(k+1) ≤ log₂(n−1).
```
In particular a non-1 integer forcing all such hits at times 1,…,L must grow at least as 1+2^[L(L+3)/2]. The integer n=1 is different: it can realize a same-level hit precisely when the chosen p_k² divides F_k. This is consistent with [the deterministic shift-1 observation](https://github.com/eliottcassidy2000/math/commit/e1e25391c36ad85319d2d3b81d7098c1a39b0779): all its possible square obstructions are transient. The construction above does not say whether those actual Fermat square divisors occur infinitely often. Indeed its profinite points are not ordinary integers: every prime ≡3 mod 4 outside P is assigned zero (the new Fermat factors have h≥1), and infinitely many such primes would force an integer to be zero, contrary to N≡1 mod4.

Thus the missing transfer is genuinely a bound on the transient large-square tail of a **fixed** integer, not better control of correlations of the eventual phases. [A growing integer-window average](https://github.com/eliottcassidy2000/math/commit/3e250e183a8cc4802b953c9fa3524a69be4e0e63) remains compatible with this obstruction, because that average places a height limit on the integer before choosing how many times to inspect.

## Exact replay

Node or browser JavaScript, wrapped in a function. Verifies eight Fermat divisor/order checks (including both factors of F_5), all 64 masks on the first six target times with or without a mod-9 head (7,680 time checks), and the same-level constraint on 999 ordinary shifts.

```js
const primes=[5n,17n,257n,65537n,641n,274177n];
const isPrime=p=>{for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>=2n;};
const X=(k,m)=>{let x=2n%m;for(let j=0;j<k;j++)x=x*x%m;return x;};
let hits=0,cases=0,orders=0,integerTests=0;
for(const [h,p] of [[0,3n],...[...primes].map((p,i)=>[i+1,p]),[5,6700417n]]){
 if(!isPrime(p)||X(h,p)!==p-1n)throw Error('Fermat factor');
 if(X(h+1,p)!==1n)throw Error('order');
 orders++;
}
for(let mask=0;mask<64;mask++)for(const head of [false,true]){
 const residues=primes.map((p,i)=>(mask>>i&1)?(p*p-X(i+1,p*p))%(p*p):0n);
 for(let k=1;k<=60;k++){
  const observed=(!head||(5n+X(k,9n))%9n!==0n)&&primes.every((p,i)=>(residues[i]+X(k,p*p))%(p*p)!==0n);
  const expected=(!head||(k%2===0))&&!(k<=6&&(mask>>(k-1)&1));
  if(observed!==expected)throw Error([mask,head,k]);hits+=Number(observed);cases++;
 }
}
for(let n=2;n<=1000;n++){
 let product=1n,lower=1n;
 for(let i=0;i<primes.length;i++){
  const p=primes[i],h=i+1;
  if((BigInt(n)+X(h,p*p))%(p*p)===0n){product*=p;lower*=1n<<BigInt(h+1);}
 }
 if(BigInt(n-1)%product!==0n||product<lower)throw Error('integer anchor');
 integerTests++;
}
return {orders,cases,hits,integerTests};
```
