# Mod64: sharp physical Hamilton-context capacity at fixed sizes nine and ten

**PROVED exact coordinate equivalence and sharp information counts.** Derives from the [mod32 observer split](https://github.com/eliottcassidy2000/math/commit/a7535d7b8a0fe53f271c017ecdc5333ec0c3a3fe) and the subsequently established [all-modulus triangular context probes](https://github.com/eliottcassidy2000/math/commit/c6d763f5705554162dd80f71f6409a0645a74973). Actual physical witnesses cover every residue combination; no abstract vector realizability assumption.

## Exact register

Let s be the size, H=F(1) odd, with F(q) the full named q-slot path-cover count. The adjusted context coordinates are K_r=(r−1)! Δ^r F(0)=r!(r−1)! P_r (P_r unordered path covers). For mod64 only r≤4 remain, since v₂(5!4!)=6. Consequently K_1 reads H mod64, K_2 reads F(2) mod64, K_3 reads F(3) mod32, K_4 reads F(4) mod32 after subtracting already known lower readings. Division by the odd factors is invertible; division by 2 explicitly lowers available precision.

As before J=Σ_{l≡3 mod4} C_l mod2, C_l directed simple cycle count (0 for l<3). The mod32 odd argument identity gives F(3)=3^s(H+16J) mod32. Let Z_d count unordered pairs of vertex-disjoint nontrivial odd directed cycles whose union omits d vertices. The odd-cycle expansion in [Grinberg–Stanley](https://arxiv.org/abs/2307.05569), Thm 1.39, has term 2^r q^(r+u) for r cycles, u uncovered. At q=2 mod64, only r=1 u≤3 and r=2 u≤1 survive. Because each cycle is odd,

    U=C_s+4C_(s−2)+8Z_1 mod16,         s odd,
    U=C_(s−1)+4C_(s−3)+2Z_0 mod8,      s even,
    F(2)=2^s + 4U or 2^s + 8U, respectively, modulo64.

At q=4 mod32, only one spanning odd cycle contributes (factor8), so F(4)=4^s+8U mod32 for odd s and F(4)=4^s mod32 for even s. Thus K4 introduces no further coordinate. At every **fixed size**, H-only equivalence modulo64 is exactly (H mod64,U,J), with possible class count at most 32·16·2=1024 for odd s; 32·8·2=512 for even s. This gives 10/9 bits. J, invisible at mod32, is visible here by K3. All coordinates are recoverable through actual ordinary-H contexts by the triangular decoder, not just through hypothetical slot queries.

## Physical completeness

Exact seeded labeled matrices attained 1024/1024 distinct states at fixed odd size9 after 7786 draws, and 512/512 at fixed even size10 after 3463 draws. At size8 a sample of 22000 attained 506 (not an exhaustive classification). Thus 10 and 9 bits respectively are sharp. No claim that all states occur at every smaller size.

The replay avoids counting cycles directly: from full Hamilton parity on every subset use H(S)=1+2·(# odd cycles supported in S) modulo4, including H(empty)=1. For each l, the parity of odd cycles in a chosen length class is the Boolean zeta transform of (H(S)−1)/2. To read J on whole V, weight each |S|=s0 by Σ_{l≥s0, l≡3 mod4} binom(n−s0,l−s0) mod2. Indeed the upper zeta transform on the Boolean support lattice is self-inverse in characteristic two. F(2) is Σ_S H(S)H(V\S) mod64, computed literally. For the first 100 sampled boards per size, independently compute F(3),F(4) through actual subset convolution and compare the formulas. All 300 checks passed.

```js

function Q(n,rand){let out=new Uint16Array(n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(rand()>>>31)out[i]|=1<<j;else out[j]|=1<<i}return out}
function prepare(n){let L=1<<n,pc=new Uint8Array(L),w=new Uint8Array(n+1);for(let s=1;s<L;s++)pc[s]=pc[s>>1]+(s&1);for(let s=0;s<=n;s++)for(let l=s;l<=n;l++)if((l&3)===3&&(((l-s)&(n-l))===0))w[s]^=1;return {pc,w}}
function read(out,P){let n=out.length,f=(1<<n)-1,D=new Uint8Array((f+1)*n),H=new Uint8Array(f+1);H[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<=f;s++){let total=0,base=s*n;for(let v=s;v;v&=v-1){let i=31-Math.clz32(v&-v),z=D[base+i];total+=z;if(z)for(let t=out[i]&~s;t;t&=t-1){let b=t&-t,j=31-Math.clz32(b);D[(s|b)*n+j]=(D[(s|b)*n+j]+z)&63}}H[s]=total&63}
let F2=0,J=0;for(let s=0;s<=f;s++){F2=(F2+H[s]*H[f^s])&63;if(P.w[P.pc[s]])J^=(H[s]>>1)&1}
let U=((F2-(2**n&63)+64)&63)>>(n&1?2:3);return [H[f],U,J,H]}
function check(out,P){let n=out.length,f=(1<<n)-1,[H,U,J,S]=read(out,P),F2=0,F3=0,F4=0,V=new Uint8Array(f+1);for(let s=0;s<=f;s++)for(let t=s;;t=(t-1)&s){V[s]=(V[s]+S[t]*S[s^t])&63;if(!t)break}F2=V[f];for(let s=0;s<=f;s++){F3=(F3+V[s]*S[f^s])&31;F4=(F4+V[s]*V[f^s])&31}
let f3=(3**n*(H+16*J))&31,f4=(4**n+((n&1)?8*U:0))&31;if(F2!==((2**n+((n&1)?4:8)*U)&63)||F3!==f3||F4!==f4)throw Error(JSON.stringify({n,H,U,J,F2,F3,F4,f3,f4}));return [H,U,J]}
let seed=0x31415926,rand=()=>{seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return seed>>>0},summary={},wit={};for(let n of [8,9,10]){let P=prepare(n),seen={},N=0,target=n&1?1024:512;for(let t=0;t<22000;t++){let A=Q(n,rand),r=t<100?check(A,P):read(A,P).slice(0,3),key=r.join(":");seen[key]??=Array.from(A);N++;if(Object.keys(seen).length===target)break}summary[n]=[N,Object.keys(seen).length];wit[n]=seen; console.log(n,summary[n]);if(n>=9&&Object.keys(seen).length!==target)throw Error("incomplete bank")}console.log(summary);

```

## Archive bridges and limit

[Mod32](https://github.com/eliottcassidy2000/math/commit/a7535d7b8a0fe53f271c017ecdc5333ec0c3a3fe) has sharp 7/6-bit context and one hidden physical J bit; mod64 sees it and one new high U bit and high H bit (hence +3 vs those earlier exact context bit counts). [Squarefree endpoint duality](https://github.com/eliottcassidy2000/math/commit/152efdd24d69b2e403f13fc8eed6e504fb1cb77d) demonstrates why retaining actual subset support gives a stronger reconstruction than aggregate degrees; here the Boolean zeta transform provides the exact length-class parity. [S203 continuation rank](https://github.com/eliottcassidy2000/abstract-structures/commit/24907f1abbf5d8261095340320423768b199cb87) distinguishes nominal coordinates and actual observation witnesses. Next: mod128 has a possible odd-size additional F(4) bit, as well as higher digits. Count physically possible states rather than merely count formal vectors. No exact integer Chan–Pak or unrestricted arithmetic claim.
