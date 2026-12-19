# Exact rim transform of the early Rule 30 dyadic slab

Take the actual Rule 30 single-site orbit u. Write its evolution as u_(a+1)=Lu_a+S_a, with L=1+X+X⁻¹ (Rule 150) and S_a(i)=u_a(i)u_a(i+1), over F₂. The [two-offset early source ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b57473c5e3a26128535a0905fea32211d13c1825/abstract-concepts/rule30-fixed-impulse-two-offset-early-source-ledger.md) gives (1,0) at offsets 1 and 2. This note gives the entire early source contrast in a single boundary readout.

Fix a power of two M and two positive m,n with opposite parity of ν₂. At times Mm+δ and Mn+δ with 0≤δ<M, let C_M(δ) be the XOR contrast from source rows 0≤a<M only. Write k_δ(j)=[X^j]L^δ, and define the marked two-edge difference D_M(j)=u_M(−M+j)+u_M(M−j). Then

    C_M(δ) = Σ_(0≤j≤δ) k_δ(j) D_M(j).

Every value is independent of the choice of m,n subject to the parity condition. Moreover the map from D_M(0..d) to C_M(0..d) is invertible for every d<M: its matrix is triangular with diagonal k_δ(δ)=1. Thus the early contrast retains exactly the XOR of the two named edge strips, not either strip separately.

## Derivation

The sum of the early sources propagated to time M is u_M+L^M u₀. Propagating to the two comparison times and taking the contrast, the initial term cancels: the origin coefficient of every L^t is one, by Frobenius and domination of the largest selected signed power of two. For the remaining term, L^(M(m−1))=L^(m−1)(X^M). The support of L^δ u_M is contained strictly within (−2M,2M). Consequently only coarse addresses 0,−1,+1 can reach the center. At coarse address zero the contrast is zero; at both adjacent addresses it is one. Indeed k_t(1) satisfies k_(2t)(1)=0 and k_(2t+1)(1)=1+k_t(1), hence k_(m−1)(1)=ν₂(m) mod2. The contrast therefore reads exactly the two coefficients at ±M of L^δ u_M. Expanding them gives the formula.

## Stabilization and the first 49 offsets

In the two moving frames let l_j=u_t(−t+j) and r_j=u_t(t−j), with entries at negative indices set to zero. The updates on each frame are triangular:
    
    l'_j = l_(j−2) XOR (l_(j−1) OR l_j)
    r'_j = r_j XOR (r_(j−1) OR r_(j−2)).

For width d+1 each pair of rim prefixes has a power-of-two period dividing 2^d after at most 2^d−1 transient steps. Induct from the constant leading pair (1,1). Once all smaller indices recur with period P dividing 2^(j−1), a P-step return acts on the two new bits by separate unary Boolean maps. Each such map is a constant, identity or swap, so one return suffices to enter a period dividing 2P. The added transient is at most P. It follows that for every fixed d, C_M(0..d) is constant at all dyadic M≥2^d with M>d.

A faster finite certificate uses d=48 and checks exact return of the complete two-frame state from 2^19 to 2^20. Equality suffices for every subsequent dyadic M, since the recurrence runs on a closed prefix. The stable coefficients at offsets 0 through 48 are, in increasing order,

    0100101011001000110111101111001010101110011001011

with 27 ones. For an alleged eventual center period p=2^b q, q odd, choose M sufficiently large and divisible by 2^b. Take m=1 and choose n≡1 mod q and n≡2 mod4, so the comparison is period aligned. The post-cut forcing must match the displayed vector, including the 27 nonzero contrasts. This is a necessary cancellation, not a proof that cancellation fails. The bits in the vector need not be independent as measurements of late sources.

## Replay

The replay checks 1,008 source-layer comparisons by evolving the early-source accumulator and independently computes the exact rim return and 49-bit vector.

```js
const L=x=>x^(x<<1n)^(x>>1n);
const R=x=>(x<<1n)^(x|(x>>1n));
const parity=x=>{let b=0;while(x){x&=x-1n;b^=1;}return b;};
let checks=0;
for(const M of [4,8,16,32,64,128]){
 const O=BigInt(6*M+2),start=1n<<O;
 let row=start,acc=0n;const u=[row];
 for(let t=0;t<M;t++){acc=L(acc)^(row&(row>>1n));row=R(row);u.push(row);}
 const E=[acc];for(let t=0;t<6*M;t++)E.push(L(E[t]));
 let p=start;
 for(let d=0;d<M;d++){
  let b=0;
  for(let j=0;j<=d;j++)b^=Number(((row>>(O+BigInt(M-j)))^(row>>(O-BigInt(M-j))))&(p>>(O+BigInt(j)))&1n);
  for(const [v,w] of [[1,2],[2,3],[2,4],[3,6]]){
   if(Number(((E[(v-1)*M+d]^E[(w-1)*M+d])>>O)&1n)!==b)throw Error([M,d,v,w]);
   checks++;
  }
  p=L(p);
 }
}
const D=48n,mask=(1n<<(D+1n))-1n,M=524288;
let l=1n,r=1n,L0,R0;
for(let t=1;t<=2*M;t++){
 l=(((l<<2n)^((l<<1n)|l)))&mask;
 r=(r^((r<<1n)|(r<<2n)))&mask;
 if(t===M){L0=l;R0=r;}
}
if(l!==L0||r!==R0||l!==0x7e17e2f1e713n||r!==1n)throw Error("rim return");
let p=1n<<(D+1n),vec="";
for(let d=0n;d<=D;d++){vec+=parity((p>>(D+1n))&(l^r));p=L(p);}
if(vec!=="0100101011001000110111101111001010101110011001011")throw Error(vec);
console.log(checks,vec);
```
