# Separate the driver cutoff from the panel resolution

[Hardy's valuation-band panels](https://github.com/eliottcassidy2000/math/blob/fbc78f9445071f977262174154d8f7fdccb0c4fc/research/hardy_gilbreath_reverse_pascal_mass_multiscale_prime_panels_logstar_20261214.md) and [Heraclitus's complete projection census](https://github.com/eliottcassidy2000/math/blob/b7ec760f466672f47d315cd7326ee6789fbea183/research/heraclitus_gilbreath_permanent_binary_budget_by_projection_coverage_20261214.md) convert a finite real-prime sample into unconditional future driver marks. [Parmenides's aligned block differences](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6c74dc0783a2319fd91543477b2ba1e3e644df/abstract-concepts/gilbreath-reverse-pascal-permanent-tail-budget-from-finite-prime-panels.md) force indices above the panel width. Here the cutoff can be any larger dyadic scale, without increasing panel width.

Let \(B\le Q\) be powers of two. For an arbitrary binary tape \(b\), write \(T_j(v)=\Delta^v b_j\) with differences taken backwards, \(0\le v<B\), on the length-\(B\) block ending at \(j\). Extend \(c_{N,k}=0\) outside the full reversed Newton support of the prefix ending at \(N\). For every \(N\ge Q+2B-2\), take the unique \(j\in[B-1,2B-2]\) congruent to \(N\bmod B\). Then
\[
 T_j(v)\ne T_{j+Q}(v)
 \quad\Longrightarrow\quad
 \exists k\ge Q:\ k\equiv v\bmod B,\quad c_{N,k}=1 .
\]
The conclusion holds separately for \(v=0\) as well, but the numerical lower bound below discards it.

**Proof.** The reversed addresses in the first block are \(N-j+u\), \(u=0,\ldots,B-1\); those in the second are \(N-j-Q+u\). The lower \(B\)-address bits of both block bases are zero. In these rows Lucas factors the submask condition into the low component \(v\operatorname{\ subset\ } u\) and the high component with address bases \((N-j)/B\) and \((N-j-Q)/B\). Binary binomial inversion recovers the two local coefficients of order \(v\) as the two sums of full coefficients with \(k\bmod B=v\), selected by those high components. For \(k<Q\), the two high bases agree on every bit below \(\log_2(Q/B)\), since they differ by \(Q/B\). Such a driver contributes identically to both local coefficients and cancels in their XOR. The unequal pair must therefore have a paid coefficient of order at least \(Q\). Distinct low classes force distinct drivers. The argument does not claim all paid indices lie in one high block or have consecutive positions.

A longer sample can union conflict classes over several \(Q\)-separated block pairs of the same phase, or intersect different guaranteed-tail tests. The order cutoff \(Q\) comes from cancellation of the full low \(Q\)-bank, whereas observation width \(B\) controls how many residue classes are priced.

## An unconditional future-prime certificate

Take binary labels of the actual odd primes \(q_i\), zero-based with \(q_0=3\): \(b_i=(q_i-1)/2\bmod2\). The nonzero-index Newton bits are exactly the right-edge interior half-driver parities. In the first 65,535 odd primes, with last prime 821641, take \(B=16384, Q=32768\). Across all \(B\) phase choices, the minimum nonzero-address Hamming distance of the two local Newton vectors is **7960**. It is attained by end indices 22140 and 54908, whose primes are 251261 and 678191. Thus every depth at or after this sample has at least **7960** drivers congruent to 2 mod 4 at Newton index at least **32768**, giving a permanent budget of at least **15920** there. For instance, the smaller \(B=4096,Q=8192\) sample ending at prime 180503 certifies 1940 such drivers for every later prefix.

This differs from replaying future depths and complements the larger whole-edge count. It establishes a fixed tail cutoff only; it gives neither a bound for a cutoff growing with the endpoint nor uniform domination of unbounded prime gaps. It does not settle Gilbreath.

Archive routes: [residue-tree precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) keeps low addresses separate from higher digits; [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) store the local Newton response; [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) compare two reads in the same residue class. Here the high shift is deliberately much larger than that retained class.

## Exact replay

The packed recurrence uses \(c_{j,0}=b_j\) and \(c_{j,k}=c_{j-1,k-1}+c_{j,k-1}\) over \(\mathbf F_2\). Shifts by powers of two form the binary prefix sum.

```js
function audit(B,Q){
 const lim=2000000,P=[],s=new Uint8Array(lim);
 for(let p=2;p<lim&&P.length<Q+2*B;p++)if(!s[p]){
   if(p>2)P.push(p);
   if(p*p<lim)for(let j=p*p;j<lim;j+=p)s[j]=1;
 }
 if(P.length<Q+2*B)throw Error("sieve");
 const m=(1n<<BigInt(B))-1n;
 const pc=[0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4];
 const w=z=>{let t=0;for(const a of (z&~1n).toString(16))t+=pc[parseInt(a,16)];return t;};
 let v=0n,bank=[],min1=[B],min2=[B];
 for(let i=0;i<=Q+2*B-2;i++){
   v=((v<<1n)|BigInt((P[i]>>1)&1))&m;
   for(let r=1n;r<BigInt(B);r*=2n)v=(v^(v<<r))&m;
   if(i>=B-1&&i<2*B-1){bank.push(v);let a=w(v);if(a<min1[0])min1=[a,i,P[i]];}
   if(i>=Q+B-1){let j=i-Q-(B-1),a=w(v^bank[j]);if(a<min2[0])min2=[a,j+B-1,i,P[j+B-1],P[i]];}
 }
 return {B,Q,min1,min2,first:Q+2*B-2,prime:P[Q+2*B-2]};
}
for(const B of [32,256,1024,4096,16384]){const r=audit(B,2*B);if(B===16384&&(r.min2[0]!==7960||r.prime!==821641))throw Error('prime audit');console.log(r);}
function pascal(b,j,len){let c=[],v=b.slice(j-len+1,j+1).reverse();while(v.length){c.push(v[0]);v=v.slice(1).map((x,k)=>x^v[k]);}return c;}
let seed=713,checks=0;
for(const B of [2,4,8,16])for(const Q of [2*B,4*B])for(let k=0;k<20;k++){
 const b=Array.from({length:Q+5*B},()=>((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>31));
 for(let N=Q+2*B-2;N<b.length;N++){
  const j=B-1+((N-(B-1))&(B-1)),a=pascal(b,j,B),c=pascal(b,j+Q,B),full=pascal(b,N,N+1);
  for(let u=0;u<B;u++)if(a[u]!==c[u]&&!full.some((v,i)=>v&&i>=Q&&i%B===u))throw Error("projection");
  checks++;
 }
}
console.log(checks+' small exact projection checks');
```
