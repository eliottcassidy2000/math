# Two equal short gaps halve the logarithmic primorial price at dyadic depth

Let (D(x)_i=|x_{i+1}-x_i|). At depth (2M), with (2M) a power of two and (M≥2), take a word of (2M+1) even positive gaps, exactly two of size (A) and the rest of size (B>A). Call it hot if its depth-(2M) apex is (B-A), and admissible if its partial sums, including zero, fail to fill the residue classes of every prime. Define (B_2(2M)) to be its least possible long gap. Then

$
 B_2(2M)=\prod_{p≤ M+1}p
$

for every sufficiently large dyadic (M). The replay certifies equality for dyadic (4≤ M≤4096); at (M=2) the answer is 12 instead of 6. This model **allows the short gap to be zero modulo 3**. It does not retain the earlier mod-3 restriction that permitted only one short gap. It neither proves actual prime occurrence nor controls the leading prime-2 wall.

## Why the cost changes by a factor of two

After the first difference, the word is in ({0,B-A}), so subsequent differences are XOR on the scaled bits. At the dyadic depth, only the two endpoints are visible (the Pascal polynomial modulo two is (1+X^{2M})). Thus a hot word has precisely one short endpoint. The remaining short gap breaks the long gaps into at most two runs totaling (2M-1); one run has length at least (M). For a prime (p≤ M+1), such a run fills the wheel unless (p\mid B). This proves the lower bound.

For the upper bound put (B=\prod_{p≤ M+1}p), choose (A\equiv0\pmod6), and fix the placement

$
                 A,\ B^M,\ A,\ B^{M-1}.
$

It is hot at depth (2M). At primes up to (M+1), the offsets are contained in (0,A,2A), only one class at 2 and 3 and at most three elsewhere. For larger primes divide residues by (B) and write (c=A/B\pmod p). The sets to cover are

$
 {0},\quad c+[0,M],\quad 2c+M+[0,M-1].
$

The choice (c=-M) nests both intervals and the singleton in the same (M+1) residues. The singleton is the new piece relative to the existing [one-short-gap primorial theorem](https://github.com/eliottcassidy2000/math/blob/849ccf28a3fb3e4d66a8da44fcc72c1b81bb52ab/research/cauchy-gilbreath-primorial-exact-all-sufficiently-large-dyadic-blocks.md).

## The tail-wheel estimate

If the displayed sets cover every residue, the two intervals alone cover at least (p-1). Thus their intersection has size at most (e=2M+2-p). Translate them to ([0,M]) and (d+[0,M-1]), with (d\in[0,p-1]) and (d=c+M\pmod p). For (p>1.99M) and large (M), intersection (le e) implies (d≥ M+1-e), since otherwise the part starting at (d) overlaps at more than (e) residues. It implies (d≤ p-M+e), since otherwise the part that wraps through 0 alone overlaps at more than (e) residues. Hence there are at most (2M+4-p) forbidden values of (c). Primes above (2M+2) cannot be filled at all.

For completeness, the CRT argument transfers with this bound rather than assuming independence of sampled shorts. Impose the nesting rule up to (1.99M) on primes above (M+1). The CRT, also imposing (A\equiv0\pmod6), selects a progression in (0<A<B) of length (K=\exp((.01+o(1))M)) by the prime number theorem. There are (m=(.01+o(1))M/\log M) remaining wheel primes. Their respective forbidden fractions (ho_p) are at most .01 for large (M). For a subset (S) of those primes, the intersection on the progression differs in count from (K\prod_{p\in S}\rho_p) by at most ((2M+2)^{|S|}), by CRT followed by rounding each residue class. Use the lower Bonferroni sum through the largest odd integer at most (m/2). Its total rounding error is at most (2^m(2M+2)^{m/2}=\exp((.005+o(1))M)). The independent-probability main term differs from (K\prod_p(1-\rho_p)) by at most (K2^m(.01)^{m/2}=o(K(.99)^m)). The main term dominates the rounding error. Thus a positive admissible (A<B) exists while (B) stays exactly at the lower bound.

At depth (4) the bound only requires (6\mid B). If (B=6), the two equal shorts and long runs occupy (0,A,2A\pmod3), so (A) would have to be a positive multiple of six less than (B), impossible. The word (6,12,12,6,12) passes every wheel, giving (B_2(4)=12). At depth 8 the replay finds (A=6,B=30). A separate ordinary sieve through 10 million found no occurrence of this placement with (B=30), for any positive short multiple of six less than 30. This absence is finite and is not needed in the proof.

**Comparison:** the sole-short theorem at depth (2M) has logarithmic price (2M+o(M)), whereas the two-short answer here is (M+o(M)). Conversely, at depth (2^j-1) every Pascal index is visible and two equal shorts always cancel. The construction is an exact dyadic-depth result, not persistence across a whole block. Next test: allow only genuine adjacent prime windows, or determine the smallest long gap when the two short marks must also satisfy the single-short model's original nonzero mod-3 rule (which prevents two equal shorts).

## Replay (JavaScript)

```js
function fixtures(){
 const ps=n=>{let b=new Uint8Array(n+1),a=[];for(let p=2;p<=n;p++)if(!b[p]){a.push(p);if(p*p<=n)for(let j=p*p;j<=n;j+=p)b[j]=1;}return a;};
 const mod=(a,p)=>(a%p+p)%p;
 const inv=(a,p)=>{for(let j=1;j<p;j++)if(j*a%p===1)return j;throw Error("not unit");};
 const rows=[];
 for(const M of [2,4,8,16,32,64,128,256,512,1024,2048,4096]){
  const pr=ps(2*M+2);
  const B=pr.filter(p=>p<=M+1).reduce((x,p)=>x*BigInt(p),1n);
  let A=null,a=0n,Q=6n;
  const T=[];
  for(const p of pr.filter(p=>p>M+1)){
   const q=BigInt(p);
   if(!T.length && Q*q*10000n<B){
    a+=Q*mod((-BigInt(M)*B-a)*BigInt(inv(Number(Q%q),p)),q);Q*=q;
   }else T.push(p);
  }
  const inverse=T.map(p=>inv(Number(B%BigInt(p)),p));
  for(let j=0;j<100000 && a+BigInt(j)*Q<B;j++){
   const x=a+BigInt(j)*Q;if(x<=0n)continue;
   if(T.every((p,i)=>{
    const c=Number(x%BigInt(p))*inverse[i]%p, s=new Uint8Array(p);
    s[0]=1;for(let k=0;k<=M;k++)s[(c+k)%p]=1;
    for(let k=0;k<M;k++)s[(2*c+M+k)%p]=1;return s.includes(0);
   })){A=x;break;}
  }
  rows.push([M,B.toString(),A?.toString()??null]);
 }
 return rows;
}
const rows=fixtures();
if(rows[0][2]!==null || rows.slice(1).some(row=>row[2]===null))throw Error("finite fixture");
console.log(rows);

// Optional actual-prime check through 10^7, at M=4, B=30.
function actual30(N=10_000_000){
 const s=new Uint8Array(N+1);
 for(let p=2;p*p<=N;p++)if(!s[p])
  for(let j=p*p;j<=N;j+=p)s[j]=1;
 const P=[];for(let p=2;p<=N;p++)if(!s[p])P.push(p);
 const hit=[];
 for(let i=0;i+9<P.length;i++){
  const A=P[i+1]-P[i];
  if(P[i]<=5||A%6||A>=30)continue;
  if(Array.from({length:9},(_,j)=>P[i+j+1]-P[i+j])
    .every((g,j)=>g===(j===0||j===5?A:30)))hit.push([P[i],A]);
 }
 return hit;
}
if(actual30().length)throw Error("unexpected actual-prime witness");
```
