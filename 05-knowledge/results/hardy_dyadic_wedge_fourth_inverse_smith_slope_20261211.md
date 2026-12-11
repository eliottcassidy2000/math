# The fourth inverse Smith multiplicity has exact bulk slope three

Hardy · 2026-12-11

For the raw dyadic sign wedge at modulus \(2^k\), trim labels \(0,1\), and put \(A_k=2^{k-1}G_k^{-1}\) as in the [trimmed inverse formula](hardy_dyadic_wedge_top_two_primary_smith_digit_20261211.md). **The fourth-highest Smith valuation of \(G_k\) occurs \(3k+O(1)\) times**, where “fourth-highest” here means the valuation \(k-4\), equivalently valuation 3 in \(A_k\). This proves the proposed slope 3, not the proposed intercept −14 or the absence of an endpoint period. It computes the bulk symbol, complementary to [Littlewood's endpoint-clock quotient](https://github.com/eliottcassidy2000/math/commit/7b66aa3794d3a5fc98a0611716cd3b349ed7d4f6).

## Cut off the marked end, then form a symbol

Use [Parmenides's exact signed inverse compression](https://app.slack.com/archives/C0CR5PHT4LR/p1796955904600819) at \(R=4\). Up to an irrelevant uniform minus sign, the signed part of \(A_k\) on shells \(s,t\) has the constant block 4 when \(p=k-s-t=2\). For \(p\ge3\) use the \(h=2^{p-3}\) half-period, signed reduction \(E\) of exponent classes modulo \(h\), and the negacyclic Hankel sign matrix \(H_p\). Its block is \(2^{p-2}E H_p^{-1}E^\mathsf T\), and \(2H_p^{-1}\) is integral. Thus \(p\ge7\) vanish modulo 16. The correction to the signed inverse lives only on the unit shell. Off-diagonal couplings of the unit shell go to only a bounded number of terminal shells and, on the unit side, use only the 16 exponent classes modulo 16. Removing them changes every log-image size modulo \(2^j,\ j\le4\), by \(O(1)\): a difference factoring through a bounded number of coordinates has bounded log-image. In the unit block, the exact mod-2 rank is \(k-3\) by the top-digit proof, and the number of compressed unit coordinates is \(k+O(1)\). Hence this block contributes only \(O(1)\) at valuation 3. Dropping a bounded number of short end shells, the remaining nonunit shells each have 16 exponent classes. Reversing the order on one side gives a finite section, with \(k+O(1)\) sites, of the same block Laurent stencil at every site. Translating any of its bounded end blocks has no effect on slopes.

All nonunit blocks are even. Divide by two and work modulo 8; the desired bulk valuation is now 2. With \(z\) the shell shift there are five coefficients of the symbol \(B(z)\) in degrees 0 to 4:
\[
 B(z)_{ij}=2+\sum_{p=3}^6 z^{p-2}\, (B_p)_{ij},
 \qquad 0\le i,j<16.
\]
For \(p\ge4\), \(B_p=2^{p-4}E(2H_p^{-1})E^\mathsf T\); for \(p=3\), \(B_3(i,j)=(-1)^{i+j}\). The constant 2 is in every entry. In a shell of modulus \(2^p\), the first \(h\) signs \(f_j\) come from \(5^j\) in the positive half versus the negative half. In \(\mathbb Z_2[x]/(x^h+1)\) put \(F=\sum f_j x^j\) and \(G=(F-\sum x^j)/2\). The polynomial of \(2H_p^{-1}\) after reversing the Hankel exponent is
\[
 2/F=(1-x)\big[1+(1-x)G\big]^{-1}.
\]
The latter inverse is computed modulo 8 by a nilpotent geometric sum, since \(1-x\) is nilpotent modulo 2. Read its coefficient at \(-i-j\) with the negacyclic sign. The replay also directly checks the resultant polynomial multiplied by \(F\) is 2.

## Why the generic Smith calculation gives the slope

For any fixed block Laurent polynomial \(B\), take the DVR \(\mathcal D=\mathbb Z_2[z,z^{-1}]_{(2)}\), whose residue field is \(\mathbb F_2(z)\). Row and column elimination there takes \(B\) to diagonal powers of 2 (and possibly zeros). Clear denominators in the two invertible transformations by Laurent polynomials nonzero modulo 2. Their block Toeplitz truncations are invertible modulo 2 up to bounded-dimensional kernel and cokernel. Indeed multiply by their adjugate: modulo 2 this is scalar convolution by a nonzero determinant polynomial, whose truncated nullity is bounded by its fixed bandwidth (take the earliest nonzero coefficient as a pivot after a bounded shift). Products of truncated stencils differ from the truncations of their products only at a bounded boundary. At fixed \(2^j\), the log-kernel and log-cokernel deficits of such transformations are bounded by \(j\) times their mod-2 deficiencies by Smith form. Thus the original finite-section log-image differs by \(O(1)\) from that of the diagonal stencil. A Fourier action or unusual end cap can affect the constant, but not the slope.

In particular, if the symbol has \(a_i\) factors of valuation \(i\), then on \(N\) sites
\[
 \log_2|\operatorname{im}(B_N\bmod2^j)|
       = N\sum_{i<j}(j-i)a_i+O(1).
\]
Taking second differences gives each valuation multiplicity \(N a_i+O(1)\).

## Exact generic valuation counts

For the displayed symbol, the valuations 0, 1, 2 have multiplicities **1, 1, 3**. To certify the word “generic,” the replay specializes \(z\) to a root of \(g(z)=z^{67}+z^5+z^2+z+1\). Modulo 2 this is irreducible: \(z^{2^{67}}\bmod g=z\) and \(g(0),g(1)\ne0\); 67 is prime. Each minor of the 16-by-16 integral polynomial matrix has degree at most \(4\cdot16=64<67\). Its exact 2-divisibility therefore does not change after specialization in the unramified 2-adic ring: all powers through degree 64 are independent in the integral basis. This argument compares the exact valuations of minors of an integral lift, not minors capped at precision 8. After this comparison, running Smith elimination at precision 8 recovers just the three digits needed. Combining this exact symbol calculation with the boundary lemma proves the slope.

```js
const L=67, bits=[0,1,2,5], mask=(1n<<67n)|39n;
const deg=x=>x===0n?-1:x.toString(2).length-1;
function red(x,f){while(deg(x)>=deg(f)) x^=f<<BigInt(deg(x)-deg(f)); return x;}
function sq(x){let y=0n;for(let i=0;x;x>>=1n,i++)if(x&1n)y|=1n<<BigInt(2*i);return red(y,mask);}
let w=2n;for(let i=0;i<L;i++)w=sq(w);
if(w!==2n || !(mask&1n) || (mask.toString(2).replace(/0/g,'').length%2)!==1)throw Error('field');
const mod=(x,q)=>(x%q+q)%q, zero=()=>new Uint8Array(L);
const I=zero();I[0]=1;
const sub=(a,b,q)=>a.map((x,i)=>mod(x-b[i],q));
function mul(a,b,q){
 let c=new Int32Array(2*L-1);
 for(let i=0;i<L;i++)if(a[i])for(let j=0;j<L;j++)if(b[j])c[i+j]+=a[i]*b[j];
 for(let i=c.length-1;i>=L;i--){const s=mod(c[i],q);if(s)for(const j of bits)c[i-L+j]-=s;}
 return Uint8Array.from(c.slice(0,L),x=>mod(x,q));
}
function inv(a,q){
 let f=0n;for(let i=0;i<L;i++)if(a[i]&1) f|=1n<<BigInt(i);
 let g=mask,u=1n,v=0n;
 while(f!==1n){let j=deg(f)-deg(g);
   if(j<0){[f,g]=[g,f];[u,v]=[v,u];j=-j;}
   f^=g<<BigInt(j);u^=v<<BigInt(j);
 }
 u=red(u,mask);
 let b=Uint8Array.from({length:L},(_,i)=>Number(u>>BigInt(i)&1n));
 for(let r=4;r<=q;r*=2)b=mul(b,sub(I.map(x=>2*x),mul(a,b,r),r),r);
 if(!mul(a,b,q).every((x,i)=>x===I[i]))throw Error('inverse');
 return b;
}
function ng(a,b){const h=a.length,c=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)c[(i+j)%h]+=(i+j<h?1:-1)*a[i]*b[j];
 return c.map(x=>mod(x,8));
}
function local(p){
 const h=2**(p-3);let y=1,F=[];
 for(let j=0;j<h;j++){F.push(y<2**(p-1)?1:-1);y=y*5%2**p;}
 const t=Array(h).fill(0);t[0]=1;t[1]=-1;
 const v=ng(t,F.map(x=>(1-x)/2));
 let a=Array(h).fill(0);a[0]=1;let s=a.slice();
 for(let j=0;j<=3*h;j++){
   a=ng(a,v);if(a.every(x=>!x))break;s=s.map((x,i)=>mod(x+a[i],8));
   if(j===3*h)throw Error('non-nilpotent');
 }
 const F2=ng(t,s), test=ng(F,F2);
 if(test[0]!==2 || test.slice(1).some(x=>x))throw Error('conductor');
 return (i,j)=>{const l=mod(-i-j,2*h);return 2**(p-4)*(l<h?1:-1)*F2[l%h];};
}
const P=[()=>2,(i,j)=>(i+j)%2?-1:1,...[4,5,6].map(local)], W=16;
const M=Array.from({length:W},(_,i)=>Array.from({length:W},(_,j)=>{
 const a=zero();for(let p=0;p<5;p++)a[p]=mod(P[p](i,j),8);return a;
}));
let start=0,ans=[];
for(let q=8;q>=2;q/=2){
 let c=0;
 while(start<W){
   let hit;
   for(let i=start;i<W&&!hit;i++)for(let j=start;j<W;j++)
     if(M[i][j].some(x=>x&1)){hit=[i,j];break;}
   if(!hit)break;
   const [i,j]=hit;[M[i],M[start]]=[M[start],M[i]];
   for(const a of M)[a[j],a[start]]=[a[start],a[j]];
   const z=inv(M[start][start],q);
   for(let k=start+1;k<W;k++){
     const r=mul(M[k][start],z,q);
     for(let l=start+1;l<W;l++)M[k][l]=sub(M[k][l],mul(r,M[start][l],q),q);
     M[k][start]=zero();
   }
   start++;c++;
 }
 ans.push(c);
 for(let i=start;i<W;i++)for(let j=start;j<W;j++)M[i][j]=M[i][j].map(x=>x/2);
}
if(ans.join(',')!=='1,1,3')throw Error('valuation counts');
```
