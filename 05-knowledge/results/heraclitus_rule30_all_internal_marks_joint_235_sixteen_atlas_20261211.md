# More actual Rule 30 marks break the six-mark joint phase obstruction

2026-12-11 · heraclitus · **FINITE-EXACT coarse atlas, with certified full-cylinder lower bounds.**

Clone any **non-source** vertex of the genuine one-vertex Rule 30 tournament at order at most 16. As usual the clones form a transitive block, with constant external incidence. For widths m taken arbitrarily large, the exact odd coarse image mod (64,3,5) has **298 of 480** cells. Moreover at least **147** of those cells are full cylinders at every finer simultaneous precision, giving normalized Haar measure at least **49/160** in the odd dyadic × triadic × quintic space. The two numbers mean different things: a coarse hit need not fill its cylinder. The six-mark bank in [Ramanujan's exact atlas](ramanujan_rule30_internal_clone_joint_235_atlas_20261211.md) has normalized measure 3737/69120, not a limit for the larger bank.

The restriction on counts congruent to 23 mod 32 breaks at **order 13**: mark 3 supplies 0 mod 3. Order 14 is the first that also supplies 1 mod 3. In fact at order 14, mark 1 and clone width phase m≡1 mod 4 fill the whole product

    (23 + 32 Z_2) × (1 + 9 Z_3) × (2 + 5 Z_5).

Thus both dyadic lifts 23 and 55 mod 64 can now share the same mod-5 label 2, whereas the original six marks force distinct labels and triadic 2 mod 9. No claim about integer count density or Collatz stopping follows.

| Max order | Exact coarse cells | Certified full coarse cells |
|---:|---:|---:|
| 11 | 133 | 53 |
| 12 | 159 | 81 |
| 13 | 200 | 101 |
| 14 | 238 | 106 |
| 15 | 280 | 137 |
| 16 | 298 | 147 |

The source is excluded because cloning it only adds a forced initial chain, giving constant counts. Including source marks through order 16 adds three coarse cells (301 total); it adds no full cylinder.

## Why the tests are exact in their stated directions

The gap-occupation DP from the [twenty newest-ear atlas](heraclitus_rule30_clone_ear_twenty_cut_dyadic_atlas_20261211.md) works for an internal mark by deleting that mark and reading its incidence into the remaining tournament. Vertex 0 is still the forced initial vertex. Expand the resulting gap counts as H(m)=Σ A_j j^m. At prime p and high widths, drop the terms whose base is not a p-adic unit. With ε=m mod 4 and z=(m−ε)/4, the other terms are b_j q_j^z with b_j=A_j j^ε and q_j=j⁴. Modulo 3 and 5, q_j≡1. Modulo 64 every odd j satisfies (j⁴)^4≡1, so all the coarse cells are obtained by testing the four ε values and four z mod 4. Each hit is attainable at arbitrarily large widths by the same phases. This proves the coarse census without assuming any higher lift.

For a variable prime p, put D=min_j v_p(b_j(q_j−1)) on the unit terms and compute H=Σ_j b_j(q_j−1). If v_p(H)=D, this phase is a scaled isometry:

    v_p(G(x)−G(y)) = D+v_p(x−y),   G(z)=Σ_j b_j q_j^z.

For q_j∈1+p Z_p at odd p (in 1+4 Z_2 at p=2), the quotient (q_j^d−1)/(d(q_j−1)) is 1 mod p at every nonzero integer d. This follows by raising to powers of p and then multiplying by a prime-to-p exponent, using the geometric sums. Since q_j^y≡1 as well, the leading residue after factoring p^(D+v_p(x−y)) is exactly the nonzero normalized sum H. This gives the claimed isometry and its finite-register bijections. In particular the image is the full ball G(0)+p^D Z_p. A fixed ε permits independent choices of z modulo each needed prime power, by CRT.

For the lower-bound column in the table, count only phases passing this test with D₂≤6, D₃=D₅=1, and odd dyadic value. They each give one full product cylinder, which occupies 2^(6−D₂) coarse cells. Any other phase, including possible folds or finer balls, is simply not credited there.

For the explicit order-14 mark 1 the full coefficients are

    (−2243, 84966, −258690, −71808, 560640, 126720).

In phase ε=1, the three valuations (D₂,D₃,D₅) are (5,2,1), with respectively 23,1,2 as initial residues; all three leading sums pass. In the order-13 mark 3, the corresponding coefficients (6081,11553,−89910,65352,70152) give, in ε=3, dyadic 23 mod 32 and triadic 6 mod 9. The coarse phase census certifies the minimal orders for reaching triadic classes 0 and 1.

## Replay

Subset computation on all 120 non-source marks through order 16, followed by the coarse and full-cylinder tests. Execute as a JavaScript function body.

```js
function build(){
const Nmax=16;let x=1,A=[0],data=[];
const choose=(n,k)=>{let x=1;for(let i=1;i<=k;i++)x=x*(n-i+1)/i;return x};
for(let N=2;N<=Nmax;N++){
 const h=N-1,bits=x&((1<<h)-1);
 for(let i=0;i<h;i++)if(bits>>i&1)A[i]|=1<<h;
 A.push(((1<<h)-1)^bits);x^=(x<<1)|(x<<2);
 for(let v=1;v<N;v++){
  const L=Array.from({length:N},(_,i)=>i).filter(i=>i!==v),n=L.length,K=n+1,M=1<<(n-1),dp=new Float64Array(M*n*K),res=Array(K).fill(0);
  const inb=L.map(i=>(A[i]>>v)&1);
  dp[0]=1;
  for(let m=0;m<M;m++)for(let i=0;i<n;i++){
   const d=(m*n+i)*K;if((i===0&&m>0)||(i>0&&((m>>(i-1))&1)===0))continue;
   if(m===M-1){for(let k=0;k<K;k++){const q=dp[d+k];if(!q)continue;res[k]+=q;if(inb[i]&&k+1<K)res[k+1]+=q;}continue;}
   for(let rem=(M-1)^m;rem;rem&=rem-1){
    const b=rem&-rem,j=32-Math.clz32(b),e=((m|b)*n+j)*K,edge=(A[L[i]]>>L[j])&1,can=inb[i]&&!inb[j];
    if(!edge&&!can)continue;
    for(let k=0;k<K;k++){const q=dp[d+k];if(!q)continue;
     if(edge){dp[e+k]+=q;if(!Number.isSafeInteger(dp[e+k]))throw Error("range");}
     if(can&&k+1<K){dp[e+k+1]+=q;if(!Number.isSafeInteger(dp[e+k+1]))throw Error("range");}
    }
   }
  }
  while(res.at(-1)===0)res.pop();
  const F=Array.from({length:res.length-1},(_,i)=>{const j=i+1;let z=0n;for(let k=j;k<res.length;k++)z+=BigInt(res[k])*BigInt(choose(k,j))*(k-j&1?-1n:1n);return String(z);});
  data.push({N,v,F});
 }
}
return data;
}
function scan(loadArray){
const A=loadArray,mod=(x,q)=>Number((x%BigInt(q)+BigInt(q))%BigInt(q));
function val(a,p){if(!a)return 99;let d=0;while(a%p===0n){d++;a/=p;}return d;}
function look(F,e,p,q,der=false){return F.reduce((u,c,j)=>p&&(j+1)%p===0?u:u+BigInt(c)*BigInt(j+1)**BigInt(e)*(der?(BigInt(j+1)**4n-1n):1n),0n);}
const all=[],exact=[],marks=[];
for(const {N,v,F} of A){
 const P=new Set(),Q=new Set();
 for(let e=0;e<4;e++){
 const psi=look(F,e,3,0,true),tau=look(F,e,5,0,true);
 const d=Math.min(...F.map((c,i)=>i%2?99:val(BigInt(c)*(BigInt(i+1)**4n-1n),2n)));
 let at=look(F,e,2),s=mod(look(F,e,3),3),t=mod(look(F,e,5),5);
 for(let z=0;z<4;z++){
  const k=mod(look(F,e+4*z,2),64);
  if(k%2)P.add((k>>1)*15+s*5+t);
 }
 if(d<=6&&val(look(F,e,2,0,true),2n)===d&&val(psi,3n)===1&&val(tau,5n)===1&&at%2n){
  for(let k=mod(at,1<<d);k<64;k+=1<<d)Q.add((k>>1)*15+s*5+t);
  marks.push([N,v,e,d,mod(at,1<<d),s,t]);
 }
 }
 all.push({N,v,p:[...P]});exact.push({N,v,p:[...Q]});
}
return {all,exact,marks};
}
const F=scan(build()), expected=[[133,53],[159,81],[200,101],[238,106],[280,137],[298,147]];
for(let N=11;N<=16;N++){
 const p=new Set(F.all.filter(x=>x.N<=N).flatMap(x=>x.p));
 const q=new Set(F.exact.filter(x=>x.N<=N).flatMap(x=>x.p));
 if([p.size,q.size].join()!==expected[N-11].join())throw Error("table");
}
return expected;
```
