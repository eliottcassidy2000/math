# Finite Collatz parity edits can cancel all persistent inverse damage

**Result.** Given any two fixed parity words of the same length, attach the *same Haar suffix* to both. The almost-sure density of inverse binary disagreements depends on only two affine invariants: M=3^(difference in odd counts, taken nonnegative), and q, the reduced carry denominator, a power of 3. The exact rate is
    (M−1)/(2M)             if q=1,
    1/2 + 3/(2M q²)       if q>1.
Hence two edited parity bits can cancel the persistent damage that either one would cause by itself. In fact the parity words 100 and 001 with a common suffix disagree in **exactly one binary source bit**, for every suffix.

## Affine comparison

Order the two words so their k-values satisfy k₀≤k₁. In length L let their canonical source residues be r₀,r₁ in [0,2^L), and put t_b=T^L(r_b) for the shortcut T. By the [Bernstein–Lagarias parity bijection](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), a Haar suffix gives the same Haar terminal value. Writing its two inverse sources as r_b+2^L N_b gives
    N₀=M N₁+c, M=3^(k₁−k₀), c=(t₁−t₀)/3^k₀.
The tail N₁ is Haar, and q is the reduced denominator of c. Because M is odd, tail bit i disagrees exactly when M(N₁ mod 2^i)/2^i + (c mod 2^(i+1))/2^i falls in an odd unit interval. If the normalized carry is t modulo 2, replace the i-bit grid by the uniform interval: the probability is
    [(M−1)/2 + min(t,2−t)] / M
for 0≤t≤2, since there are (M−1)/2 full pairs of units and one remaining unit. The grid error is O_M(2^−i). If q=1, t tends to 0 or 2. Otherwise the limiting periodic offsets are 2a/q over all units a modulo q. Their mean tent height is 1/2+3/(2q²) by [the single-flip carry calculation](https://github.com/eliottcassidy2000/math/commit/32d24c2fd808a1d54f669e1fa9de03540e1833e9). The same finite-window strong-law squeeze works here: for each fixed phase only O(M) cells contain a test boundary, and the other K-bit windows eventually have constant indicators on their cells. The displayed density follows.

When M=1 and q=1, the tails differ by an ordinary integer. In this case the number of changed bits is finite almost surely, not just density zero. The probability at bit i is 2 dist(c / 2^(i+1), Z), since translation rotates two equal semicircles on the binary residue circle. This is summable for fixed c, and the first Borel–Cantelli lemma proves finiteness. If c=0 the tails agree literally for every suffix. For 100 and 001 (time runs left to right), the residues are 5 and 4, and both terminal offsets are 2; equivalently T³(8N+5)=T³(8N+4)=3N+2. Only the bottom binary bit changes.

## A precise spacing rule for two opposed flips

Suppose the two words have one odd parity moved from position i to position i+d across only zero bits; all other bits agree, and b odd parities precede the moved odd bit. If k is the common total count and a=k−b−1 odd parities follow the move, their unnormalized intercept difference is
    ΔC = 2^i (2^d−1) 3^a .
More explicitly T^L(x)=(3^k x+C)/2^L on that branch. Thus the carry denominator is 3^max(0,k−v₃(ΔC))=3^max(0,b+1−v₃(2^d−1)), because 2^L and the ordinary residue difference do not affect this denominator. For odd d the last valuation is zero; for even d it is 1+v₃(d). Consequently the damage has finite support almost surely **exactly when 2·3^b divides d**. This is an actual cancellation scale at fixed prefix weight. In particular, an adjacent swap always leaves positive-density damage, whereas a sufficiently spaced swap can eliminate it.

## Finite random corruption, with the limits in order

For a fair prefix of length L, flip each of its bits independently with rate ε>0, then paste the same independent Haar suffix. Let Δ be the difference in odd counts of the resulting prefixes. Conditional on m flips it is a fair ±1 walk of length m, so its maximal point mass is O((m+1)^−1/2). The absolute difference between the resulting almost-sure tail density and 1/2 is at most 3^(-|Δ|)/2 under either formula above. Summing this weight and then averaging over m gives an O((1+εL)^−1/2) bound on the mean absolute deviation (split the binomial law at half its mean). The order matters: the infinite inverse tail is compared after a *finite* corruption block. This says nothing about the model with continuing parity noise or the convergence of positive integer Collatz orbits.

The replay checks 2,667 prefix pairs by 85,344 literal parity-suffix comparisons, including 201 checks of the swap denominator. The route-edit analogy comes from [the marked isogeny edit-poset study](https://github.com/eliottcassidy2000/math/commit/2a6cd88e6e22d0b9e022209925a479f7b0989fc0), but the cancellation test here is ternary arithmetic of a Collatz affine carry, not an isogeny diamond.

```js
const m=(x,n)=>(x%n+n)%n;
function eg(a,b){if(!b)return [a,1,0];const [d,x,y]=eg(b,a%b);return [d,y,x-Math.floor(a/b)*y];}
const inv=(a,b)=>m(eg(a,b)[1],b);
function path(x,L){let key=0,k=0;for(let t=0;t<L;t++){const b=x%2;key+=b*2**t;k+=b;x=(b?3*x+1:x)/2;}return {key,k,x};}
let pairs=0,literal=0,swap=0;
for(let L=1;L<=6;L++){
 const K=2**L,A=[];
 for(let r=0;r<K;r++){const {key,k,x}=path(r,L);A[key]={r,k,t:x};}
 for(let i=0;i<K;i++)for(let j=i+1;j<K;j++){
  const [u,v]=A[i].k<A[j].k?[A[i],A[j]]:[A[j],A[i]],d=3**u.k,M=3**(v.k-u.k);
  let q=d,a=v.t-u.t;while(q>1&&a%3===0){q/=3;a/=3;}
  for(let n=0;n<32;n++){
   const z=m(M*n+a*inv(q,32),32),P=path(v.r+K*n,L+5),R=path(u.r+K*z,L+5);
   if(Math.floor(P.key/K)!==Math.floor(R.key/K))throw Error("unequal suffix");literal++;
  }
  pairs++;
 }
 for(let i=0;i<L;i++)for(let j=i+1;j<L;j++){
  const V=2**(j+1),mask=2**i-1;
  for(let z=0;z<K;z++)if((z%V&~mask)===0){
   const u=A[z+2**i],v=A[z+2**j],b=path(u.r,i).k;
   let Q=3**u.k,a=v.t-u.t;while(Q>1&&a%3===0){Q/=3;a/=3;}
   let h=0,D=j-i;if(D%2===0){h++;while(D%3===0){D/=3;h++;}}
   if(Q!==3**Math.max(0,b+1-h))throw Error("spacing");swap++;
  }
 }
}
console.log({pairs,literal,swap});
```
