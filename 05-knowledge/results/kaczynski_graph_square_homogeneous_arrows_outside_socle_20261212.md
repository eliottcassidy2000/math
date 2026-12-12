# Prescribed symplectic square-root arrows outside the kernel

Extend [Shannon's socle arrow theorem](https://github.com/eliottcassidy2000/math/blob/1b945e0c38cab04f7eaf7f933939b27ab2595c64/05-knowledge/results/shannon_graph_square_nonsemisimple_socle_arrow_20261212.md) to arbitrary marked depths for a homogeneous primary. On one corrected primary subtract the scalar square root as there. It remains to count alternating symplectic T with T²=N and Tp=z. Here N is nilpotent with all Jordan chains of the same length L≥2 over the coefficient field K of size Q (characteristic two). Let b be their multiplicity. No claim is made for mixtures of different nonsimple lengths on the same primary.

## Criterion and exact counts

If 4 does not divide b there is no root. Otherwise write R=K[t]/(t^L), N=t, and V=R^b. Keep the R-valued symplectic form ⟨,⟩ whose top coefficient recovers the physical K-form. For p≠0 let a be its t-adic valuation, h=L−a and p0=p/t^a modulo t^h. The unmarked root count W is
```
W = |Sp_b(K)| Q^((L−1)b(b+1)/2)
      / [ |Sp_(b/2)(K)| Q^((2L−1)(b/2)(b/2+1)/2) ].
```
The complete list of nonzero counts is:

| Output | Test | Number |
|---|---|---:|
| valuation a | z0=z/t^a and p0 have independent reductions mod t, and ⟨p0,z0⟩=0 mod t^h | W·Q^(b/2)/[(Q^(b/2)+1)(Q^(b−1)−Q)Q^((b−1)(h−1))] |
| valuation a+1, h≥2 | w=z/t^(a+1) and p0 have independent reductions mod t, and ⟨p0,w⟩=0 mod t^(h−1) | W/[(Q^(b/2)+1)(Q^(b−1)−Q)Q^((b−1)(h−2))] |
| z=0, h=1 | always | W/(Q^(b/2)+1) |

Nothing else is possible for p≠0. For p=0 require z=0, and then there are W roots. In particular orthogonality must be checked at the surviving truncated length, not just mod t or on the kernel. This is an exact finite gluing test for a marked lift in one and the same module frame.

## Why two truncated pairing tests suffice

The square of a Jordan length j splits into lengths floor(j/2) and ceil(j/2). Since L≥2 and the target has a single positive size, every T-chain must have length 2L. Its multiplicity b/2 must be even: for a symplectic alternating nilpotent T, the power forms are all alternating, so the differences of successive ranks are even. Conversely the paired length-2L shift realizes the target type. All such roots are a single orbit under the symplectic centralizer of N, by paired-chain conjugacy. That centralizer is Sp_b(R); the stabilizer of a root is Sp_(b/2)(K[s]/s^(2L)), with t=s² and T=s. Quotienting gives W; reduction to the field in either group has one factor Q^(r(r+1)/2) per extra ring layer in symplectic rank-space dimension r (the kernel consists of I+t^j times a symplectic Lie algebra element).

In the canonical root regard p as a vector over K[s]/s^(2L). If its s-valuation is 2a, then p0 and s p0 are independent modulo t: in a free basis over K[s]/s^(2L), p0 has a nonzero constant coefficient, whereas s p0 has only its corresponding linear coefficient. The R-valued pairing vanishes, since every scalar read of ⟨p0,Tp0⟩ is an odd-power alternating form of T. This gives the first row. If its s-valuation is 2a+1, then T p has t-valuation a+1 unless h=1, when it is zero. For h≥2 choose w so T w=p0 in the canonical representative; p0,w have the same independent and orthogonal property, read mod t^(h−1). This proves necessity.

For sufficiency, primitive independent isotropic pairs over R/(t^h) extend to symplectic bases by choosing their duals and clearing mutual pairings. Such a basis lifts to R by the same construction, or by lifting the symplectic isometry layer by layer. In the second row one initially has w only mod t^(h−1); add a suitable multiple of t^(h−1) of a dual vector to kill its pairing with p0 mod t^h, preserving the prescribed output. Thus Sp_b(R) is transitive on each set of prescribed pairs in the table, subject to the given valuations and arrow type. The canonical model realizes each.

## Counting within each orbit

For fixed h, the number of possible nonzero inputs of valuation a is (Q^b−1)Q^(b(h−1)). With a fixed input, the number of allowed outputs in either nonzero row is (Q^(b−1)−Q)Q^((b−1)(k−1)), respectively k=h or h−1: the truncated orthogonal hyperplane has free rank b−1, and its leading vector must avoid the Q multiples of the input. For the canonical T, the number of inputs at even s-valuation is (Q^(b/2)−1)Q^(b(h−1)+b/2), at odd valuation it is (Q^(b/2)−1)Q^(b(h−1)). In the corresponding orbit the output is completely determined by the input. Divide those numerators by the orbit size and multiply by W. This gives the formulas and counts physical specified arrows, not just their similarity types.

## Exact check in a nonsocle primary

At Q=2,L=2,b=4 there are 240 unmarked roots. A primitive input has 4 roots to a specified same-depth output in the allowed orbit or 8 to a specified one-step-deeper output. A kernel-tail input has 32 roots to a specified nonzero allowable output or 48 roots to zero. The replay enumerates every alternating matrix over the dual numbers (4096 choices) and all 65,536 ordered arrows, without sampling.

```js

const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]], J=[2,1,8,4];
const alt=Array.from({length:64},(_,p)=>{let a=[0,0,0,0];for(let i=0;i<6;i++)if(p>>i&1){let [x,y]=E[i];a[x]^=1<<y;a[y]^=1<<x;}return a;});
const mul=(a,b)=>a.map(v=>b.reduce((w,l,j)=>w^((v>>j&1)?l:0),0));
const dot=(x,y)=>{let z=x&y,t=0;while(z){z&=z-1;t^=1;}return t;};
const mv=(a,v)=>a.reduce((z,x,i)=>z|dot(x,v)<<i,0);
const b=(v,w)=>dot(v,mv(J,w));
const ans=Array.from({length:256},()=>new Uint16Array(256));
let nr=0;
for(const x of alt)for(const y of alt){
 const A=mul(J,x),B=mul(J,y);
 if(mul(A,A).some(Boolean))continue;
 if(mul(A,B).some((z,i)=>(z^mul(B,A)[i])!==(1<<i)))continue;
 nr++;
 for(let v=0;v<256;v++){const p=v&15,q=v>>4,z=mv(A,p)|((mv(A,q)^mv(B,p))<<4);ans[v][z]++;}
}
const ind=(v,w)=>v&&w&&v!==w;
for(let v=0;v<256;v++)for(let z=0;z<256;z++){
 const p=v&15,q=v>>4,x=z&15,y=z>>4;
 let want=!v?(z?0:240):0;
 if(p){
  if(ind(p,x)&&!b(p,x)&&!(b(q,x)^b(p,y)))want=4;
  if(!x&&ind(p,y)&&!b(p,y))want=8;
 }else if(q&&!x){
  if(ind(q,y)&&!b(q,y))want=32;
  if(!y)want=48;
 }
 if(ans[v][z]!==want)throw Error([v,z,ans[v][z],want]);
}
if(nr!==240)throw Error(nr);
console.log([nr,'65536 marked inputs/outputs agree']);
```
