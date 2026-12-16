# Widening preserves the whole centered read palette and gives simultaneous square-root cells

The [widened first-strip lift](https://github.com/eliottcassidy2000/math/blob/efa22d19f93640bc6e9b4e6d467e492daaa4bfd7/research/collatz-widened-rooted-layout-shared-square-root-first-strips.md) preserves the ten ratios and builds narrow-read witnesses at the first wrap. On the centered 30-wrap layout, the same widening preserves **every open strip's flip support and full normalized raw word**, even where several scales overlap. Any finite list of such reads, including finitely many repetitions, can be realized simultaneously by distinct cells at square-root radius after enough widening. This includes the eight named-support raw reads on both rails. It does **not** preserve the unchanged gap-12 board, give missing exact Petersen edges, or prove descent.

## Palette invariant

Write the old lower orders m_i=ρ_i(M+σ)−σ, with σ=51/5 on plus or 9/5 on minus. This holds for all ten ratios of the centered layout. Let s=±1 and D=4^k. The [genuine first-hop widening](https://github.com/eliottcassidy2000/math/blob/557e25d86d3feddf3d8c5634a5f9e3020543e1f2/research/collatz-actual-mergers-unbounded-bit-position-square-aperture.md) gives lower orders n_i=D m_i+(1−D)s, gap 12D, and centered coordinate X=D(M+σ). Then n_i=ρ_i X−σ', where σ'=Dσ+(D−1)s and 0<σ'<12D on either rail. At a fixed product phase θ=P/X in the limit, each integral index j=θ/ρ_i has one strip in the offset from θX:
```
[-jσ', j(12D−σ')).
```
All left endpoints stay negative and all right endpoints stay positive. On each side the order of endpoints is exactly the order from the j's and hence unchanged. Scale i gives quotient parities (j−1,j−1) before its strip, (j,j−1) inside, and (j,j) afterward (mod 2). Nonintegral indices keep their original floor parity on both histories far out. Because each order is odd, subtracting known product parity gives these quotient bits from literal remainders. Therefore the whole ordered list of open-interval raw profiles at each phase survives, not just the XOR of the two histories. The [30-wrap named-support gap](https://github.com/eliottcassidy2000/math/blob/9544811bb9439706a318a8e4f99478322c616055/research/collatz-30-wrap-named-support-raw-eight-fixed.md) explains why preserving the raw word is the stronger statement; the [isolated pentagon](https://github.com/eliottcassidy2000/math/blob/93a95d2d13092d5a8350636e3149ef62d67aeebe/research/collatz-isolated-five-cycle-fourteen-wraps-raw-gap.md) supplies the nested-strip calculation.

## One quadratic root for several distinct phases and offsets

Prescribe a finite multiset of reads, with positive rational phases θ_e; if an old read lies in a wide phase interval, choose any interior rational phase. At an exact phase keep the designated open offset interval. Divide that interval by θ_e D and add σ. In these normalized coordinates the intervals converge as D increases, and have strictly positive limiting widths, since 0<σ+s<12. For unbounded outside intervals take any finite interior subinterval first. Write J_e for fixed closed subintervals of positive width strictly inside these limits. To hit a read it suffices that
```
(C−q²a_e²)/D belongs to J_e,  P_e=θ_e(DM+C−q²a_e²).
```
Choose rational positive factors f_e g_e=θ_e, and a common denominator q so q f_e, q g_e are integral. Let M≡M0 mod L be the old root progression. Choose C in a bounded-length interval near D times a real constant strictly larger than all the upper endpoints of J_e, with C≡q²−DM0 mod 8q² L_odd. For sufficiently large D, the sequence (C−q²a²)/D crosses each J_e with mesh O(D^(−1/2)); choose all the needed a_e as distinct nonnegative integers. This handles narrow regions and repeated rows independently without extra CRT primes per read.

Put B=(DM0+C)/q². It is an integer congruent to 1 modulo 8 L_odd. Solve u²≡B mod DL via an odd unit square root and a 2-adic square root, then take positive representatives tending to infinity. Set M=(q²u²−C)/D. The desired physical products are precisely
```
P_e=(q f_e (u−a_e)) (q g_e (u+a_e)).
```
At a shared phase distinct a_e make distinct products; at different phases they are automatically distinct for large u. Balancing f_e,g_e arbitrarily close to sqrt(θ_e) gives radius (sqrt(max θ_e)+ε) sqrt(min n_i) for every fixed ε>0 (choose the approximation with spare room). If all queried phases are strictly below a fixed bound Ccap, the entire square can be kept below Ccap times the least order by the same spare room. This adapts the [single-root square construction](https://github.com/eliottcassidy2000/math/blob/efa22d19f93640bc6e9b4e6d467e492daaa4bfd7/research/collatz-widened-rooted-layout-shared-square-root-first-strips.md), but selects each report in its own row interval before factoring.

## Replay

At D=4^20 all eight raw words in the named-support bank coexist on each widened rail. The following uses unbalanced rational factors to keep the integer replay short; the aperture constant above comes from balancing them. This replay also illustrates why tracking the interval, rather than preserving a specific old offset, is necessary.
```js
const T=[[1n,1n,0n],[21n,11n,102n],[26n,11n,153n],[27n,22n,51n],[126n,121n,51n],[156n,121n,357n],[216n,121n,969n],[336n,121n,2193n],[16n,11n,51n],[36n,11n,255n]];
const rows=[[2772n,798489],[6864n,389464],[4752n,960481],[5616n,825157],[4576n,539402],[7392n,642032],[2376n,257779],[6336n,948382]];
const q=242n,D=4n**20n,L=371712n,O=363n,mod=(x,m)=>(x%m+m)%m;
function sqrt(n){let l=0n,h=1n;while(h*h<=n)h*=2n;while(h-l>1n){const x=(l+h)/2n;if(x*x<=n)l=x;else h=x;}return l;}
for(const s of [1n,-1n]){
 const M0=s===1n?223017n:148683n,lo=128n*D,p=8n*q*q*O;
 const C=lo+mod(q*q-D*M0-lo,p),B=(D*M0+C)/(q*q);
 let R=[0n],H=1n;
 while(H<D*L/O){R=R.flatMap(x=>[x,x+H]).filter(x=>mod(x*x-B,2n*H)===0n);H*=2n;}
 let u=R[0];while(mod(u,O)!==1n)u+=H;u+=100000n*H*O;
 const M=(q*q*u*u-C)/D;if(M%L!==M0)throw Error("root");
 const n=T.map(([a,b,d])=>D*((a*M+(s===1n?d:12n*(a-b)-d))/b)+(1n-D)*s);
 const used=new Set();
 for(const [th,raw] of rows){
  const e=[-10000n*q*D,10000n*q*D];
  for(let i=0;i<n.length;i++){const [a,b]=T[i];if(th*b%(q*a))continue;const j=th*b/(q*a),low=q*j*n[i]-th*D*M;e.push(low,low+12n*q*j*D);}
  e.sort((a,b)=>a<b?-1:a>b?1:0);
  let found=false;
  for(let i=0;i+1<e.length;i++){
   const mid=(e[i]+e[i+1])/2n,v=th*C-mid;if(v<0n)continue;
   const a=sqrt(v/(th*q*q)),x=q*(u-a),y=th*(u+a),P=x*y;
   let got=0;for(let i=0;i<n.length;i++){
     if(P/n[i]%2n)got|=1<<i;if(P/(n[i]+12n*D)%2n)got|=1<<(10+i);}
   if(got!==raw||P>=31n*n[0]||x<=0n||y>=n[0]||x>=n[0]||used.has(P))continue;
   used.add(P);found=true;break;
  }
  if(!found)throw Error([String(s),String(th),raw]);
 }
}
```
