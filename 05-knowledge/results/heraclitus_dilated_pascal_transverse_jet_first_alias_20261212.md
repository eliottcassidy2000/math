# Dilated Pascal marks: independent transverse jets, and the first alias

**Proved.** [Parmenides's mod-p² transverse test](https://app.slack.com/archives/C0CR5PHT4LR/p1797064398350739) extends coefficientwise through precision p^p. The first possible interaction is at precision p^(p+1), where the transverse p-th jet and the zeroth jet have the same residue read. Below transverse degree p the valuation formula is exact at every precision.

## Initial form at any integral precision

For an integer polynomial P(Z,Y) expand in the transverse coordinate T=Y−1−Z:

    P(Z,Y) = sum_j A_j(Z) T^j,        A_j in Z[Z].

Fix q=p^d with d≥1. Put Z=X^q, U=X^(q/p), and Delta=(1+X)^q−1−X^q. The dilated read equals sum_j A_j(X^q) Delta^j. For a polynomial let v_p mean the minimum valuation of its coefficients, including ∞ for zero. The naive jet score is

    mu = min_j (v_p(A_j)+j).

Assume some A_j is nonzero. Since Delta is divisible by p, the read is divisible by p^mu. The lowest coefficient digit of Delta/p is

    L(U) = sum_(1≤j<p) (−1)^(j−1) U^j/j     in F_p[U].

Indeed for 0<a<q, binom(q,a)=(q/a)binom(q−1,a−1); the latter binomial is nonzero modulo p by Lucas. Thus only a=j q/p survive division by p and reduction; their residues give the displayed finite logarithm.

Define C_j(Z)=A_j(Z)/p^(mu−j) mod p when v_p(A_j)+j=mu, and C_j=0 otherwise. In particular C_j=0 for j>mu. For r=0,...,p−1 form

    E_r(Z) = sum_(j≡r mod p) C_j(Z) L(Z)^((j−r)/p).

**Exact first-read rule:** the valuation of the dilated read equals mu if and only if some E_r is nonzero. If all vanish, the valuation is at least mu+1, and the first digit of the jet score does not decide it.

To prove this, reduce the read divided by p^mu. In characteristic p, U^p=Z, so L(U)^p=L(Z). Collecting by exponents modulo p gives exactly sum_r E_r(Z)L(U)^r. Over F_p(Z) the element U defines a purely inseparable extension of degree p (Z is not a p-th power). The polynomial L(U) has degree p−1 and nonzero U coefficient, so it is not in the base field, using the basis 1,U,...,U^(p−1). Therefore it too has degree p, and the powers 1,L(U),...,L(U)^(p−1) are linearly independent. This proves the rule. It is independent of d: no comparison of potentially overlapping *individual* monomials is needed.

## Consequences for lift tests

* If the transverse degree is less than p, each E_r has at most one term. Consequently the valuation is exactly mu, even when mu is large.
* More generally, for 1≤e≤p, the read vanishes modulo p^e exactly when every A_j with j<e is divisible by p^(e−j). If this fails, the smallest score is <e≤p and only independent powers can occur.
* To test modulo p^(p+1), first require A_j divisible by p^(p−j) for j<p. At the next digit the conditions are A_j divisible by p^(p+1−j) for 1≤j<p and

      A_0/p^p + L(Z)·A_p = 0 mod p.

  For j>p there is no condition at this precision. The mixed equation replaces two separate conditions on A_0 and A_p.
* Thus the first alias is real. Let Lhat be any integer lift of L. For P=T^p−p^p Lhat(Z), mu=p but the read vanishes modulo p^(p+1) at every dyadic or prime-power dilation q in its own characteristic. Taking any positive power M of this example gives a gap of at least M between the naive score pM and the actual valuation, so an all-precision theorem cannot merely add a bounded error to the naive jet score.

This describes a linear marked ledger, including all coefficient choices and possible cancellations at the first nontrivial score. It does not ensure these marks, weights or corrections can occur in integer absolute-difference chambers.

## Replay

For p=2,3,5 and d=1,2, the following checks independent jets against the integral coefficients and checks the first alias directly.

```js
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]||0n)+(b[i]||0n));
function mul(a,b){const c=Array(a.length+b.length-1).fill(0n);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]+=x*y));return c;}
function val(a,p){let m=Infinity;for(let x of a){if(!x)continue;let v=0;while(x%p===0n){x/=p;v++}m=Math.min(m,v)}return m}
for(const p of [2,3,5])for(const d of [1,2]){
 const q=p**d,P=BigInt(p),D=Array(q+1).fill(0n);
 let c=1n;for(let j=1;j<q;j++){c=c*BigInt(q-j+1)/BigInt(j);D[j]=c}
 let powers=[[1n]];for(let j=1;j<=p;j++)powers.push(mul(powers.at(-1),D));
 for(let k=0;k<20;k++){
  let read=[],mu=Infinity;
  for(let j=0;j<p;j++){
   const a=[BigInt((k+3*j)%7)-3n,BigInt((k*j+2)%5)-2n].map(x=>x*P**BigInt((k+j)%6));
   mu=Math.min(mu,j+val(a,P));
   const sc=Array(q+1).fill(0n);sc[0]=a[0];sc[q]=a[1];
   read=add(read,mul(sc,powers[j]));
  }
  if(val(read,P)!==mu)throw Error([p,d,k]);
 }
 const lattice=Array(q*(p-1)+1).fill(0n);
 for(let j=1;j<p;j++){
  let a=1;while((a*j)%p!==1)a++;
  lattice[q*j]=-(P**BigInt(p))*BigInt(j%2?a:p-a);
 }
 if(val(add(powers[p],lattice),P)<p+1)throw Error("alias");
}
```
