# Six of the first twenty Rule 30 ears fill 13/16 of the odd dyadic classes

2026-12-11 · heraclitus · **FINITE-EXACT ear atlas; residues at every precision.**

Use [Euclid's actual one-vertex Rule 30 attachments and transitive clone ear](euclid_rule30_clone_ear_dyadic_cylinders_20261211.md), and let H_n(m) be the Hamilton-path count after the n-th mark is replaced by m clones. For every b≥7, with 1≤n≤20 and m≥b, the attainable residues modulo 2^b are **exactly all odd residues except 7 mod 16 and 9 mod 32**. That is 13/16 of the odd residues, improving Euclid's first-fifteen atlas. Six cuts suffice, and no five of the first twenty cuts suffice. One optimal set is

    n = 8, 10, 16, 17, 18, 20.

Each included cylinder prescribes every remaining finite shortcut Collatz parity suffix by the usual parity-vector bijection. This is not a statement about hitting all dyadic classes, about dense integer heights, or about Collatz convergence.

## Subset computation and certificate

Instead of enumerating old permutations, use a polynomial path DP on (visited set, last old vertex). The universal source 0 is forced to be first and cannot have clones before it. A transition i→j carries weight 1 if the direct old arc exists; it carries an additional term z if i beats the mark and the mark beats j. The latter permits an occupied clone gap, regardless of the direct arc. At the final vertex multiply by 1+z if the mark can follow it and by 1 otherwise. This counts the same occupied-gap coefficients c_k in H_n(m)=Σ c_k k!S(m,k). Internal eligible gaps use distinct old vertices of the two opposite incidence types, so at most min(in,out)+1 gaps can be occupied including the ends. Sum of transition polynomials gives all c_k at once.

The coefficient A_j of j^m, for j≥1, is Σ_(k≥j)(−1)^(k−j) binom(k,j)c_k. For the atlas one only needs these coefficients mod 2^16; every entry below is certified by a unique minimum valuation strictly smaller than 16. Even j vanish modulo 2^b once m≥b, so write F(m)=Σ_(j odd) A_j j^m.

For clarity, the divided-difference test from Euclid's extension can also be stated as an exact metric identity. Put D=min_(j odd) v₂(A_j(j²−1)); v₂(0)=∞. If the minimum is attained exactly once, then within each exponent parity ε,

    v₂(F(ε+2x)−F(ε+2y)) = D+v₂(x−y)     (x≠y).

Indeed for every a≡1 mod 8 the factors (a^(2^k)+1)/2 are odd, so v₂(a^d−1)=v₂(a−1)+v₂(d) for nonzero d; the normalized odd factors and j^ε cannot change the unique minimum. Thus the slope-normalized map is an isometry on each residue register and induces a bijection at every power of two. The odd-base image of each parity is one full cylinder modulo 2^D. Any solution for x modulo 2^(b−D) can be lifted to arbitrarily large x, enforcing m≥b. When b=D the same statement holds with modulus 1.

| Ear n | D | Even m | Odd m |
|---:|---:|---:|---:|
| 8 | 4 | 1 | 5 |
| 9 | 6 | 19 | 3 |
| 10 | 5 | 21 | 13 |
| 11 | 5 | 11 | 3 |
| 12 | 7 | 107 | 43 |
| 13 | 5 | 27 | 3 |
| 14 | 5 | 11 | 19 |
| 15 | 4 | 5 | 1 |
| 16 | 5 | 29 | 21 |
| 17 | 4 | 15 | 11 |
| 18 | 4 | 3 | 15 |
| 19 | 4 | 1 | 5 |
| 20 | 5 | 25 | 17 |

The small ears n≤7 contribute only the singleton classes 1, −5, −7 and −3, already covered by the stated union. Reading the table modulo 128 proves the exact union, including its missing cylinders. For the minimum-cut claim, target 13, 29, and 25 mod 128 force cuts 10, 16, and 20, respectively. Even at b=7 these targets are not supplied by the small singleton classes. Target 1 is covered by cuts 8, 15, or 19 (or the constant small ears). Target 27 requires 13 or 17, and target 51 requires 14 or 18. These are three disjoint additional cut requirements. The displayed six-cut cover attains the lower bound.

Archive connection: the repository's [carry specialization](../../00-navigation/S152.md) keeps the occupied visit as a separate degree tag. Here retaining that tag inside subset path DP avoids the factorial permutation census, and the resulting coefficient valuations determine the stable 2-adic cylinders.

## Replay

JavaScript function body. The large arrays are intentional; the computation works modulo 2^16 with no rounding or upper-width extrapolation.

```js
const nmax=20; let x=1,A=[0],data=[];
const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
for(let n=1;n<=nmax;n++){
 const bits=x&((1<<n)-1),K=Math.min(bits.toString(2).replaceAll('0','').length,n-bits.toString(2).replaceAll('0','').length)+3,N=1<<(n-1),dp=new Uint16Array(N*n*K),res=Array(K).fill(0);
 dp[0]=1;
 for(let m=0;m<N;m++)for(let i=0;i<n;i++){
  const d=(m*n+i)*K;if((i===0&&m>0)||(i>0&&((m>>(i-1))&1)===0))continue;
  const eligible=(bits>>i)&1;
  if(m===N-1){for(let k=0;k<K;k++){const q=dp[d+k];if(!q)continue;res[k]=(res[k]+q)&65535;if(eligible&&k+1<K)res[k+1]=(res[k+1]+q)&65535;}continue;}
  for(let rem=(N-1)^m;rem;rem&=rem-1){
   const b=rem&-rem,j=32-Math.clz32(b),e=((m|b)*n+j)*K,edge=((A[i]>>j)&1),can=eligible&&(((bits>>j)&1)===0);
   if(!edge&&!can)continue;
   for(let k=0;k<K;k++){const q=dp[d+k];if(!q)continue;
    if(edge){dp[e+k]+=q;}
    if(can&&k+1<K){dp[e+k+1]+=q;}
   }
  }
 }
 while(res.at(-1)===0)res.pop();
 let F=Array.from({length:res.length-1},(_,i)=>{const j=i+1;let z=0n;for(let k=j;k<res.length;k++)z+=BigInt(res[k])*BigInt(choose(k,j))*(k-j&1?-1n:1n);return String(z&65535n);});
 data.push({n,coeff:res.slice(1),F});
 for(let i=0;i<n;i++)if(bits>>i&1)A[i]|=1<<n;
 A.push(((1<<n)-1)^bits);x^=(x<<1)|(x<<2);
}
function v(z){if(!z)return Infinity;let d=0;while(z%2n===0n){d++;z/=2n;}return d;}
const rows=data.slice(7).map(({n,F})=>{
 const a=F.map((x,j)=>j%2?0n:BigInt(x)), w=a.map((x,j)=>v(x*BigInt((j+1)**2-1))), d=Math.min(...w);
 if(w.filter(x=>x===d).length!==1||d>=16)throw Error("unproved cylinder "+n);
 const r=[0,1].map(e=>Number(a.reduce((t,x,j)=>t+x*BigInt(e?j+1:1),0n)&((1n<<BigInt(d))-1n)));
 return [n,d,r];
});
const good=(x,rs)=>rs.some(([n,d,a])=>a.includes(x%(1<<d)));
const keep=rows.filter(r=>[8,10,16,17,18,20].includes(r[0]));
for(let x=1;x<128;x+=2){
 const expected=x%16!==7&&x%32!==9;
 if(good(x,rows)!==expected||good(x,keep)!==expected)throw Error("union");
}
return rows;
```
