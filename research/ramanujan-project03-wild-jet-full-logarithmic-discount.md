# The full logarithmic wild-jet reverse discount is attained in every shell

The [near-sharp logarithmic discount](https://github.com/eliottcassidy2000/math/blob/9e3aaec70fbb2818b6fb1c74eae3e8844f6a0049/research/project03-wild-jet-reverse-discount-logarithmic-sharp.md) can be made exact, with no log-log loss. The key is to switch the *short length* to a power of p, rather than make the displacement estimate uniform by discarding a whole low digit block.

Work under the [one-long-branch marked reverse formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/134a17c26dfb75a2f96502fed4ee0aae92c26ea9/sources/project03-exact-reverse-one-long-wild-jet.md): assume its distinct offset residues, fixed residue characteristic p, fixed positive stride deficit a, and ρ=v_R(p). Set F(n)=v_p(n!), w(n)=an+F(n). All costs below are in p-digits, so multiply by ρ for uniformizer digits.

Take integers t≥L≥1, C=p^t, B=p^L−1, largest long grade H=C+B, and common short length M=B+1=p^L. Then the exact forward and reverse costs are

    forward = w(C)+w(B),
    reverse = w(C)+max(0,w(B)−t).

In particular the discount is min(w(B),t). Choosing L=t attains the entire universal upper bound t=floor(log_p H) in every shell. The short length need not grow nearly as large as the long one: for large t choose the least L with w(p^L−1)≥t. Then L≤t and p^L=O_(p,a)(t).

## Proof

For an input grade j and output grade n, put i=n−j and r=M−1−j=B−j. The reverse spill cost is w(i)−v_p binom(i−1,r). If i≤C it is at most w(C), attained with i=C,j=0 since all t low digits of C−1 are p−1. The isolated short grades also cost at most w(C). For i=C+v>C, feasibility gives 1≤v≤r≤B. The r factors of the binomial numerator run from C+v−r to C+v−1 and include C exactly once, with all other displacements strictly less than C in absolute value. Consequently
     
    v_p binom(C+v−1,r)=t+F(v−1)+F(r−v)−F(r).

Also w(C+v)=w(C)+w(v). Thus the high spill is exactly

    w(C)−t+a v+v_p(v)+F(r)−F(r−v).

Since r≤B, the factorial part is at most F(B). For v=B−z with 0≤z<B, the all-(p−1) choice B=p^L−1 gives v_p(v)=v_p(z+1)≤z, so a v+v_p(v)≤aB. At v=r=B both bounds are attained. Taking the max with w(C) proves the reverse formula. The forward statement follows from the existing forward law and w(C+B)=w(C)+w(B).

This is a marked local inclusion, not global Frobenius gluing or an assertion of extra content in the [original Project 03 offset theorem](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-03/src/P/M35734.lean#L88-L130). The latter identifies the offset and collects common stride powers; the lattice calculation studies the local cost of undoing that marked offset.

## Archive dictionary

The nearest [split sampler card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/project03-wild-offset-tame-stride-splitting.md) removes the deficit by changing reads. Here the reads remain fixed and the short length selects the carry. The binary analogue in the [sliding cube proof](https://github.com/eliottcassidy2000/math/blob/5882d62ca3063b38dfe6835737e2e188a4e0887f/research/ramanujan-gilbreath-sliding-cube-rank-and-sharp-lag-independence.md) is the all-ones coefficient word of (1+x)^(2^d−1), which turns a face bank into a rolling check. Both use a complete digit block; the invariants differ (denominator valuation versus parity-query rank).

## Replay

Checked 624 parameter triples and 923,598 high spill positions by independent factorial valuations, with shell exponents up to 19. The replay verifies the discrete optimization, not a new Lean compilation.

```js
function F(n,p){let out=0n;while(n){n/=p;out+=n}return out}
function vp(n,p){let out=0n;while(n>0n&&n%p===0n){out++;n/=p}return out}
const mx=(a,b)=>a>b?a:b;let cases=0,spill=0,maxShell=0n;
for(const p of [2n,3n,5n,7n])for(const a of [1n,2n,4n])
for(let L=1n;p**L<=128n;L++)for(let t=L;t<=L+12n;t++){
 const C=p**t,B=p**L-1n,H=C+B,W=n=>a*n+F(n,p);
 // Every i<=C costs at most W(C), attained at j=0.
 let rev=W(C);
 for(let v=1n;v<=B;v++)for(let r=v;r<=B;r++){
  const i=C+v;
  const bor=F(i-1n,p)-F(r,p)-F(i-1n-r,p);
  if(bor!==t+F(v-1n,p)+F(r-v,p)-F(r,p))throw Error('valuation');
  rev=mx(rev,W(i)-bor);spill++;
 }
 if(rev!==W(C)+mx(0n,W(B)-t))throw Error('maximum');
 if(W(B)>=t&&W(H)-rev!==t)throw Error('discount');
 cases++;maxShell=mx(t,maxShell);
}
console.log({cases,spill,maxShell:Number(maxShell)});
```
