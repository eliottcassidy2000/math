# Markov target tapes: clustered sparse Rule 30 inverse damage and a persistence limit

[Heraclitus's fair-tape noise law](https://github.com/eliottcassidy2000/math/commit/85ed081f8269757ca80d28c109fa783391aa6ad0) extends to a stationary **symmetric Markov** target with switch probability p between successive bits. Given the target, flip each bit independently at rate e. Let D_N count the inverse disagreements in N sites, and Z_p be the damage from one isolated flip. For 0<p≤1/2 there is an absolute C with
```
d_TV(Law(D_N), CPois(Ne, Law(Z_p))) ≤ C(e+Ne²)/p .
```
For each fixed 1/2<p<1 the same law holds with a constant depending on p. This covers the combined sparse/noisy persistent limit when e=lambda/N and Np→infinity.

## Exact mark law

Write q=1−p and use the four Rule 30 inverse states with maps g_0=(0,2,3,3), g_1=(2,0,1,1), as in [Euclid's Markov reset](https://github.com/eliottcassidy2000/math/commit/611fe8f72d9d4587a9c363e6c52daed433bc181c). Just after applying a bit b, the conditional stationary state distribution on states 0,1,2,3 is
```
mu_0=(q,0,p,2q)/(1+2q),    mu_1=(q,1,q,0)/(1+2q).
```
Indeed mu_b is the image by g_b of q mu_b+p mu_(1−b) (the symmetric Markov tape is reversible). Substitution gives the displayed solution and synchronization gives uniqueness.

For two inverses sharing a tape after the first flip, group unordered distinct state pairs into A={02,03}, B={12,13}, C={01}, D={23}. A and B emit one changed bit on entry, C and D emit none. From A the next bits 0,1 lead to A,B; from B they lead to D,C; from C either bit leads to A; from D they coalesce. Put A_b,B_b,C_b for the remaining-damage generating functions after the last true target b, not counting the current pair's emission. Then
```
A0=z(q A0+p B1),    A1=z(p A0+q B1),
B1=p+q C1,          B0=q+p C1,
C1=z(p A0+q A1).
```
Equivalently with L=z p/(1−zq),
```
A0=L B1,     B1=p/[1−q³z²−p q z(1+qz)L].
```
At the flipped bit the two states enter A or B depending on the original state before the update. Their A probabilities conditional on last true bit 0 or 1 are 1/(1+2q) or 2q/(1+2q) respectively: apply g_0 and g_1 to the same state under q mu_b+p mu_(1−b). That bit itself always emits one difference. Therefore
```
H_p(z)=E[z^Z_p]=z(A0+2q B0+2q A1+B1)/(2(1+2q)).
```
At p=1/2 this is z/(4−2z−z²). Differentiating the transfer gives
```
E Z_p = 1 + [(1+4q(1+q)^2)/p + 8q + 4q²]/[2(1+2q)]
      ~ 17/(6p)  as p→0 .
```
At p→0, substituting z=exp(−ps) gives the Laplace transform
```
E exp(−s p Z_p) → 1/3 + (4+3s)/[6(1+5s+2s²)] .
```
The limit has an atom 1/3 at zero and a continuous mixture of exponential laws on the rest. In the sparse joint limit, p D_N has compound Poisson intensity lambda with these marks. The limiting *scaled* variable has mass exp(−2lambda/3) at zero, although the chance of **exactly zero** disagreements still tends to exp(−lambda). Those are different questions when short bursts vanish in the scaling.

## Coupling that does not square-charge the mixing length

Use the same left and right reset guards as the fair-tape construction, but give each flipped site a window with radius at most one third its nearest-flip separation (and at most its distance to the boundary). This leaves a gap proportional to the separation between successive windows. The chance a window side has no reset of length r is O(exp(−c p r)) for 0<p≤1/2. To see this uniformly, the mean shortest reset is O(1/p) by Euclid's formula. Conditioning on its first bit multiplies the maximum mean by at most two (stationary first bit is fair); a fresh block conditioned on the prior symbol just mixes those two starting cases. Markov's inequality for blocks of C/p sites gives uniform probability at least a half of resetting in each block, regardless of the preceding bits. The same estimate bounds the expected distance to a right-edge guard by O(1/p).

Conditional on the flip set, decouple the true target windows into independent Markov windows by sequential maximal coupling. The transition across a gap of length g has distance at most |1−2p|^g from stationarity, even given the previous windows. Once the starting bit is coupled, the rest of that window can use identical transition random bits. Complete each independent window on both sides with independent Markov continuations conditional on its endpoints; the completed targets are iid auxiliary tapes. If all relevant guards succeed and every window is coupled, their isolated marks are exactly the inverse damage, with no damage left in the gaps. Additional noise outside the observed target sites can be ignored except when it hits the first guard to the right, costing O(e/p).

The expected sum of all guard and decoupling errors is O(e/p+Ne²/p). For boundaries sum exp(−c p d) against one flip, and for interactions sum exp(−c p d) against each possible pair of flips; both sums cost O(1/p), not its square. Then replace independent Bernoulli arrivals by Poisson arrivals with error O(Ne²). For p>1/2 the same reasoning uses fixed positive mixing and guard constants. The tape need not have independent bits, and the noisy tape itself need not be Markov: infinitely many unflipped reset guards suffice for both inverses to be well-defined.

## Replay

An independent iteration on the original eight Markov inverse states and thirty-two paired states agrees with the reduced generating function at 30 (p,z) samples.

```js
function replay(){
const G=[[0,2,3,3],[2,0,1,1]], D=(a,b)=>(a^b)>>1;
function formula(p,z){
 const q=1-p,l=z*p/(1-z*q),B1=p/(1-q**3*z*z-p*q*z*(1+q*z)*l),
 A0=l*B1,A1=z*(p*A0+q*B1),C=z*(p*A0+q*A1),B0=q+p*C;
 return z*(A0+2*q*B0+2*q*A1+B1)/(2*(1+2*q));
}
let rows=0,out=[];
for(const p of [.04,.14,.33,.5,.76,.95]){
 const P=(a,b)=>a===b?1-p:p;let R=Array(8).fill(1/8);
 for(let k=0;k<3000;k++){
  const S=Array(8).fill(0);
  for(let a=0;a<4;a++)for(let b=0;b<2;b++)for(let y=0;y<2;y++)S[G[y][a]*2+y]+=R[a*2+b]*P(b,y);
  R=S;
 }
 for(const z of [.13,.44,.8,.97,1]){
  let A=Array(32).fill(1);
  for(let k=0;k<3000;k++){
   const B=A.slice();
   for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let y=0;y<2;y++)if(a!==b){const i=(a*4+b)*2+y;B[i]=0;
    for(let w=0;w<2;w++){const u=G[w][a],v=G[w][b];B[i]+=P(y,w)*z**D(u,v)*A[(u*4+v)*2+w];}
   }
   A=B;
  }
  let h=0;for(let a=0;a<4;a++)for(let w=0;w<2;w++)for(let y=0;y<2;y++)
   h+=R[a*2+w]*P(w,y)*z*A[(G[y][a]*4+G[1-y][a])*2+y];
  if(Math.abs(h-formula(p,z))>1e-10)throw Error([p,z,h,formula(p,z)]);rows++;
 }
 const q=1-p,mean=1+((1+4*q*(1+q)**2)/p+8*q+4*q*q)/(2*(1+2*q));
 out.push({p,mean});
}
return {rows,out};}
console.log(replay());
```
