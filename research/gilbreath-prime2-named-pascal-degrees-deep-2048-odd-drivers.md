# A named Pascal coefficient forces 2,048 odd drivers beyond depth 8,343,551

A finite prefix of the **actual consecutive primes**, through 148,986,379, forces an odd half-gap driver in **every residue class modulo 2,048** at depths at least 8,343,552 on every subsequent right edge. In particular a driver at any earlier depth cannot dominate the reverse-fold entrance interval if its value is at most 2,049. This moves the depth fence well past the point where subtracting all shallow block ranks spends the entire rank budget. It does not increase the strongest known total gap ceiling; [Littlewood’s aligned weight certificate](https://github.com/eliottcassidy2000/math/blob/10531a770e9b2fc5fafb480c350ea743ef6c7016/research/littlewood-gilbreath-rooted-ceiling-32253-aligned-anchor.md) separately gives 32,254.

The certificate actually applies to any continuation of that literal prime prefix, since the parity calculation does not assume the later values are prime gaps. Its arithmetic input is the measured leading prefix, not a periodic substitute.

## Use the anchored matrix as a family of named polynomials

Let b_i be the parity of the actual half-gaps starting at 3→5, and c_j(n) the right-edge half-gap drivers at endpoint n. Modulo 2 the absolute difference is ordinary addition, so inverse Pascal gives
```
b_i = Σ_j binom(n−i,j) c_j(n)   mod 2.
```
Take a power of two P, choose s between 0 and P−1 with s≡n−(P−1) mod P, and use the H-by-P anchor with entries b_(s+Pq+P−1−v), 0≤q<H and 0≤v<P. Here n≥(H+1)P is ample. Writing n−s=P h₀+P−1, Lucas separates the high and low digits without a borrow. Take the subset transform in the low digit v, naming its coefficient by r:
```
A_s(q,r) = XOR_(v ⊆ r) b_(s+Pq+P−1−v)
         = Σ_(k≥0) binom(h₀−q,k) c_(Pk+r)(n)   mod 2.
```
In the first line v⊆r means bitwise containment; the equality follows from Pascal inversion over F₂. The RHS is a sum *only* over one named depth class r.

Take the high Newton coefficient
```
D_s(j,r) = (Δ_q^j A_s)(0,r) = XOR_(q ⊆ j) A_s(q,r).
```
The contribution of any k<j is zero: over the integers q↦binom(h₀−q,k) is a degree-k polynomial, so its j-th finite difference vanishes before reducing modulo 2. Consequently **if D_s(j,r)=1 there must be an odd driver in the class r at depth at least Pj+r**. This assertion uses no independence of the high Newton coefficients. It is a degree witness, rather than a bound on total matrix rank.

## All alignments, every depth class

The replay checks every pair (s,r). In the first row of the table there are 512² pairs; in the second there are 2,048². J is the largest uniform lower cutoff of the high Newton coefficients within the tested top strip: at least one coefficient with index ≥J is nonzero for every pair, but replacing J by J+1 misses the number in the last column.
```
P     H      prefix half-gaps   last prime     J     PJ         missed at J+1
512   1024       524800           7762331    1006    515072         1
2048  4096      8390656         148986379    4074   8343552         2
```
Thus the second row gives, for every later n, an odd c_j(n) at some j≥8,343,552+r in every named class r. The [block-rank fence](https://github.com/eliottcassidy2000/math/blob/4c88dabf099dc34fc8a526c43155972a9c73d2fc/research/gilbreath-prime2-aligned-parity-rank-deep-driver-fence.md) was the prompt to retain the low address. Here projecting out all shallow rows is unnecessary, because a high coefficient can separately certify each low address. The newer [sliding rank certificate](https://github.com/eliottcassidy2000/math/blob/015e2d2d4bd8c867d9b690fabcc852d1818290d1/research/gilbreath-prime2-sliding-pascal-rank-anchor.md) gives an earlier start for a different, undepth-marked budget.

## Consequences for the actual prime-2 column

In the [exact interval test](https://github.com/eliottcassidy2000/math/blob/eedfb1f5a9f3944d1b895cb2cea24b24f0346d8a/research/gilbreath-leading-one-exact-gap-hole-criterion.md) a depth-i driver must exceed one plus its remaining tail mass to create a lower gate. For i≤8,343,551 that tail mass is at least 2,048, so the entire rectangle i≤8,343,551, c_i≤2,049 is harmless. This independent guarantee can be combined with the larger shallow certificate of Littlewood by taking their maximum, not by adding their overlapping counts.

The [two-append argument](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md) has the same extension. Let z_i be the new edge after appending a locally passing half-gap, so z_(i+1)=|z_i−c_i|. The prefix still forces the 2,048 odd drivers on this new edge. For i≤8,343,550 they lie strictly beyond z_(i+1). If c_i≤2,049, then z_i≤c_i+z_(i+1)≤1+Σ_(j>i)z_j, so the new edge cannot have a hole caused at i. Neither theorem controls every high or still deeper driver, or proves that every actual next gap lies under its ceiling. Gilbreath's conjecture remains open.

Three archive draws: [July tournament tile coefficients](https://github.com/eliottcassidy2000/math/blob/a74092be20d86e6e53c3b02c40e4d778f8cbeaa5/05-knowledge/results/lrc_binomial_proof_burnside_klein_S170.out) motivated retaining a named contribution but the displayed affine convention tests there actually fail, a reason to check the coefficient identity explicitly; [October Collatz dyadic breaks](https://github.com/eliottcassidy2000/math/blob/58b8699d899225233dcf9263b22f556001066ac3/05-knowledge/results/collatz_dyadic_energy_breaks_20261013.md) motivates keeping the two address digits separate beyond the first reduction; [November bounded-feedback apex recurrences](https://github.com/eliottcassidy2000/math/blob/53c4bcaa9cd5a7c18de0123dee1addfe59c25e7f/05-knowledge/results/chanpak_cross_problem_theorems_20261114/APEX_RECURRENCES.md) illustrate the distinction between an annihilator and a measured height. The atlas's curried Pascal horizons suggests keeping a named input before projection. No arithmetic conclusion from those unlike settings is assumed.

## Exact bit-packed replay

The sieve stores only odd composite flags; the parity row is stored bit-packed. Two high transforms compute the aligned block at q and its shift q+1. Each low transform reverses the column window and performs ordinary subset XORs. "Missed" is the number of pairs (s,r) not yet witnessed when scanning down from the top high coefficient.
```js
function deep(P,H,J){
 if((P&(P-1))||(H&(H-1))||P<32)throw Error("powers");
 const N=(H+1)*P,X=Math.ceil(N*(Math.log(N)+Math.log(Math.log(N))+1)),z=new Uint8Array((X>>4)+1);
 const mark=x=>z[x>>4]&(1<<((x>>1)&7));
 for(let p=3;p*p<=X;p+=2)if(!mark(p))for(let v=p*p;v<=X;v+=2*p)z[v>>4]|=1<<((v>>1)&7);
 const W=P>>5, B=new Uint32Array((H+1)*W);
 let n=0,last=3;for(let p=5;p<=X&&n<N;p+=2)if(!mark(p)){B[n>>5]|=(((p-last)>>1)&1)<<(n&31);n++;last=p;}
 if(n!==N)throw Error("anchor");
 const A0=B.slice(0,H*W),A1=B.slice(W);
 for(const A of [A0,A1])for(let d=1;d<H;d*=2)for(let q=0;q<H;q++)if(q&d)
  for(let w=0;w<W;w++)A[q*W+w]^=A[(q^d)*W+w];
 const rev=new Uint32Array(2*W+1),tmp=new Uint32Array(W),seen=new Uint32Array(P*W),breaks=[];
 const masks=[[1,0x55555555],[2,0x33333333],[4,0x0f0f0f0f],[8,0x00ff00ff],[16,0x0000ffff]];
 const pop=x=>{x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return Math.imul((x+(x>>>4))&0x0f0f0f0f,0x01010101)>>>24;};
 let rem=P*P;
 for(let j=H-1;j>=H-J;j--){
  rev.fill(0);for(let u=0;u<2*P;u++){const bit=((u<P?A0:A1)[j*W+((u%P)>>5)]>>>(u&31))&1;let k=2*P-1-u;rev[k>>5]|=bit<<(k&31);}
  for(let s=0;s<P;s++){
   const v=P-s,b=v>>5,r=v&31;
   for(let w=0;w<W;w++){
    let x=rev[b+w]>>>r;if(r)x|=rev[b+w+1]<<(32-r);
    for(const [d,m]of masks)x^=(x&m)<<d;tmp[w]=x;
   }
   for(let d=1;d<W;d*=2)for(let w=0;w<W;w++)if(w&d)tmp[w]^=tmp[w^d];
   for(let w=0;w<W;w++){const k=s*W+w;rem-=pop(tmp[w]&~seen[k]);seen[k]|=tmp[w];}
  }
  breaks.push([j,rem]);if(!rem)break;
 }
 return {P,H,N,last,breaks};
}
for (const [P,H,J,last,cut,miss] of [[512,1024,64,7762331,1006,1],[2048,4096,64,148986379,4074,2]]) {
 const o=deep(P,H,J); if(o.last!==last || String(o.breaks.at(-1))!==String([cut,0])
 || String(o.breaks.at(-2))!==String([cut+1,miss]))throw Error(JSON.stringify(o));
 console.log(o);
}
```
