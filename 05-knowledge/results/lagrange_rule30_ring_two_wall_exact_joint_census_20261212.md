# Exactly which singular Rule 30 rings can a wall rescue?

[Hardy's ring/strip rank census](./hardy_rule30_boolean_jacobian_boundary_rank_20261212.md) and [Weil's forbidden triple](https://app.slack.com/archives/C0CR5PHT4LR/p1797043471662819) distinguish boundary conditions at one step. The exact joint law gives a stronger comparison: among inputs with a singular ring response, about **77.4651%** can be made full rank by choosing one of the two right walls. This is conditional on a singular ring, not the probability that a typical strip is rescued.

Use bits (a,b,c) for full rank with right wall 0, right wall 1, and the ring, respectively. The left wall is arbitrary and has no effect on the response. On width w≥3, let H_(abc)(w) count the inputs. Use generating series with coefficient z^(w−1); at w=1,2 the table uses the same monodromy reads purely as a formal initialization, not the Boolean ring with repeated neighbor positions.

All eight series have common denominator
```
Q(z) = (1−2z)(1+z)(1−z³)(1−z−2z³).
```
The following are their numerator coefficient lists in increasing powers of z:
```
000   0,  0,  1,  0, −3, −2
001   0,  1, −1,  1,  4,  2, −1, −2
010   0,  0,  0,  2, −4,  1, −3,  2
011   0,  1,  0, −5,  1, −1,  6
100   0,  1, −1,  1, −6, −1,  0,  4
101   2, −4, −1, −2,  7,  3, −1, −2
110   0,  1,  0, −3, −3,  0,  3,  2
111   0
```
At width six the eight counts are (5,31,3,5,8,4,8,0).

## Transfer and all-orders certificate

A response vector obeys the backward step T(x,y)=[[1+y,1+x],[1,0]]. Store the first bit f, the last bit ℓ, and the prefix matrix R starting from the identity. Appending bit s replaces (f,ℓ,R) by (f,s,RT(ℓ,s)). The two strip reads are the (1,1) entries of RT(ℓ,0) and RT(ℓ,1), because the initial pair on the right is (v_w,0) and full rank asks that a nonzero v_w lead to nonzero v_0. The ring bit is det(I+RT(ℓ,f)), since a nonzero periodic response is exactly a nonzero fixed vector. The transfer is an integer counting operator on 64 states (two endpoint bits and a 2×2 binary matrix).

The finite certificate below computes the first 90 coefficient vectors. Multiplying by Q(z), it checks the stated polynomial numerators and all residuals after degree seven. This proves the generating functions in all degrees, not just those 90: starting at index eight, each residual is one fixed output functional on the j-th iterate of an initial vector under the same 64-dimensional transfer. By Cayley–Hamilton, 64 consecutive initial zeros imply all subsequent terms are zero.

## The conditional law

The 000 series simplifies to (z²+z³)/[(1−z³)(1−z−2z³)]. With the width convention z^w, multiply by z. Hardy's total singular-ring series has dominant pole with numerator z+6z³ at the factor 1−z−2z³ (the root-of-unity and constant corrections have no pole there). Therefore at its positive root ρ=1/1.69562077…,
```
Pr(either wall works | ring singular)
  → 1 − ρ²(1+ρ) / [(1−ρ³)(1+6ρ²)]
  ≈ 0.77465118.
```
Conversely, the same table gives about 34.1833% ring-invertible among inputs where at least one wall is good (ratio of numerators at ρ). These do not contradict the exponential rarity of a wall being good on an unconditional fair input. This census concerns one-step Boolean response matrices, not the image or preimages of the nonlinear automaton.

```js
const mul=(A,B)=>{let P=0;for(let i=0;i<2;i++)for(let j=0;j<2;j++){let s=0;for(let k=0;k<2;k++)s^=(A>>(2*i+k)&1)&(B>>(2*k+j)&1);P|=s<<(2*i+j);}return P;};
const T=(x,y)=>(1^y)|((1^x)<<1)|4;
let v=Array(64).fill(0n);v[9]=1n;v[57]=1n; // first,last,state
let rows=[];
for(let w=1;w<=90;w++){
 let h=Array(8).fill(0n),next=Array(64).fill(0n);
 for(let q=0;q<64;q++)if(v[q]){
  const A=q&15,b=q>>4&1,a=q>>5&1;const r0=mul(A,T(b,0))&1,r1=mul(A,T(b,1))&1,r=mul(A,T(b,a));
  const good= ( (r&1)^1)&((r>>3&1)^1) ^ ((r>>1&1)&(r>>2&1));
  h[4*r0+2*r1+good]+=v[q];
  for(let c=0;c<2;c++)next[32*a+16*c+mul(A,T(b,c))]+=v[q];
 }
 rows.push(h);v=next;
}const den=[1,-2,-1,-1,4,5,0,-2,-4];
const numer=[
 [0,0,1,0,-3,-2],
 [0,1,-1,1,4,2,-1,-2],
 [0,0,0,2,-4,1,-3,2],
 [0,1,0,-5,1,-1,6],
 [0,1,-1,1,-6,-1,0,4],
 [2,-4,-1,-2,7,3,-1,-2],
 [0,1,0,-3,-3,0,3,2],
 []];
for(let i=0;i<rows.length;i++)for(let j=0;j<8;j++){
 const val=den.reduce((t,c,k)=>t+BigInt(c)*(rows[i-k]?.[j]??0n),0n);
 if(val!==BigInt(numer[j][i]??0))throw Error("generating function");
}
console.log(rows[5].map(String));
```
