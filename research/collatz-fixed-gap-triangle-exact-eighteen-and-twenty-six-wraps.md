# Actual merger triangles: 18 wraps for differences, 26 for raw incidence

In either same-rail fixed distance-12 merger progression, at sufficiently large orders, the exact minimum common cap is **18 wraps** for a triangle of pairwise parity-difference supports. To make those reads a **raw one-token incidence bank** takes **26 wraps**, allowing a fixed complement of each reply and a separate choice of baseline history at each scale. Both thresholds have literal product witnesses on both rails. This sharpens the [three-wrap veto](https://github.com/eliottcassidy2000/math/blob/03052758783ebffe81d602e0d6b46ff54865864d/research/collatz-fixed-gap-three-wrap-triangle-obstruction.md). It also distinguishes pairwise differences from raw queries: a triangle can already exist in the former model while its nonincident third history still gives the wrong baseline value.

## One shifted center through wrap 25

Write g=12, L=1536. On plus, smaller orders have residue r=297. A shared read at smaller and larger orders m_i,m_j with wrap indices a>b forces D=a m_i−b m_j in (-12a,12b), with D=(a−b)r mod L. Checking a,b<=25 gives precisely a−b divisible by five and D=−51(a−b)/5. On minus replace r by 1227 and 51 by 9: the transformation D -> −D−12(a−b) preserves the open interval and takes r to −r−12 mod L. At wrap 26 an additional pair (26,25) appears, so this lemma is not assumed there.

Consequently every shared read through wrap 25 satisfies a(m_i+sigma)=b(m_j+sigma) exactly, with sigma=51/5 or 9/5. The shifted orders are (L/5)n_i, all n_i congruent to 1 mod 5 on plus or 4 mod 5 on minus. Root a triangle at its minimum shifted order x0. Its two other scales rho_i=(m_i+sigma)/x0 are reduced fractions u/v>1 with u<=W, u=v mod5, and both numerator and denominator units mod5. At common product phase theta, the wrap number for scale rho_i is j_i=theta/rho_i when integral. For product P=theta*x0+epsilon, the active interval is exactly
```
epsilon in [-sigma*j_i, (12−sigma)*j_i).
```
These intervals are nested: a larger wrap index has the larger interval. Thus if the nonincident third scale is eligible at the phase, only the two *smallest* eligible orders can be an exact pair support. For a strictly narrower third interval either exposed side has length at least 9/5. A nonintegral index on the third gives no toggle, for large x0 uniformly over this finite phase set. Finally theta<W+1: at equality the common cap P<(W+1)m_min would require epsilon<−sigma(W+1), below all strip starts with j<=W.

For raw incidence remove the known common product parity from each reply. At an active endpoint the smaller/larger histories have quotient parity j and j−1 modulo two. On the silent nonintegral scale the parity is floor(theta/rho). On a narrower integral third strip, the two exposed sides give the two possible parities. A fixed baseline choice for each scale must make the three baselines agree at every read. This extra compatibility is what the differential 18-wrap witness lacks.

## Threshold witnesses and the finite lower check

The exact finite tests give:
```
mode        minimum W     (rho_1,rho_2)         theta for 01,02,12
differences    18          (14/9,8/3)           14,8,56/3
raw            26          (26/21,12/7)         26,24,156/7
```
The raw witness uses **larger, smaller, larger** as its baseline histories. It therefore does not assert the same minimum for a convention that fixes *larger* as the marked history on every scale. All three unused indices in both witnesses are nonintegral. In particular the raw witness uses only the centered-shift form even at wrap 26, and the exceptional wrap pair (26,25) is not needed.

For these witnesses choose n0=B(h+5k) with B=9 or 21 respectively and h such that n0 has the required class mod5. Set each m_i=(L n0 rho_i−5sigma)/5 and P_e=floor(theta_e L n0/5). All products are affine integer functions of k, with constant fractional parts. Choose k by CRT so the three products are divisible by 29,31,37 respectively; their leading coefficients are units at those primes. Each prime and its complementary factor are valid cell coordinates for large k. This is the [same-source product lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md), with explicit factors. For example, the plus raw witness has smaller orders 593097513, 734311209, 1016738601 and products 15420535603, 14234340556, 13217601945. The replay checks the lower thresholds and all four witnesses:

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let a=2;a<=25;a++)for(let b=1;b<a;b++){
 const t=(a-b)*297%1536;
 const ds=[t,t-1536].filter(d=>-12*a<d&&d<12*b);
 const want=(a-b)%5?[]:[-51*(a-b)/5];
 if(ds.join()!==want.join())throw Error([a,b,ds]);
}
function test(W,raw){
 const R=[];for(let a=2;a<=W;a++)for(let b=1;b<a;b++)
 if(gcd(a,b)===1&&(a-b)%5===0)R.push([a,b]);
 const out=[];
 function edge(x,y,z,ox,oy){
  const [a,b]=x,[c,d]=y,u=a*c/gcd(a,c),v=gcd(b,d);
  for(let k=1;k*u<(W+1)*v&&k*u*b<=W*v*a&&k*u*d<=W*v*c;k++){
    const p=k*u*z[1],q=v*z[0],j1=k*u*b/(v*a),j2=k*u*d/(v*c);
    const x0=(j1%2)^ox,y0=(j2%2)^oy;
    if(raw&&x0!==y0)continue;
    if(p%q===0){
      if(z[0]*b>z[1]*a&&z[0]*d>z[1]*c)return [k*u,v];
    }else if(!raw||Math.floor(p/q)%2===x0)return [k*u,v];
  }
 }
 for(let i=0;i<R.length;i++)for(let j=i+1;j<R.length;j++)
 for(const o of raw?[0,1,2,3,4,5,6,7]:[0]){
  const a=[1,1],b=R[i],c=R[j],x=o&1,y=o>>1&1,z=o>>2&1;
  const A=edge(a,b,c,x,y),B=edge(a,c,b,x,z),C=edge(b,c,a,y,z);
  if(A&&B&&C)out.push([b,c,A,B,C,o]);
 }
 return out;
}
if(test(17,false).length||!test(18,false).length||test(25,true).length)
 throw Error("lower bound");
const setups=[
 [9,[[1,1],[14,9],[8,3]],[[14,1],[8,1],[56,3]],18,0],
 [21,[[1,1],[26,21],[12,7]],[[26,1],[24,1],[156,7]],26,5]
];
for(const [B,R,T,W,o] of setups)for(const s of [1,-1]){
 let h=1;while(B*h%5!==(s===1?1:4))h++;
 const pred=T.map(([a,b])=>[1536*B*a/b,Math.floor(1536*B*h*a/(5*b))]);
 const q=[29,31,37];let k=0;
 while(pred.some(([a,b],i)=>(a*k+b)%q[i]))k++;
 const m=R.map(([a,b])=>(1536*B*(h+5*k)*a/b-(s===1?51:9))/5);
 for(let j=0;j<3;j++){
   const P=pred[j][0]*k+pred[j][1], absent=[2,1,0][j];
   if(P>=(W+1)*m[0]||P/q[j]>=m[0]||q[j]>=m[0])throw Error("cell");
   const bg=P%(m[absent]+12*(o>>absent&1))%2;
   for(let i=0;i<3;i++){
     const x=P%m[i]%2,y=P%(m[i]+12)%2;
     if((x!==y)!==(i!==absent))throw Error("strip");
     if(W===26&&bg!==(o>>i&1?y:x))throw Error("incidence");
   }
 }
}
```

Archive bridges: [prime-layer multiclock cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivate the common center, [physical tournament read robustness](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) distinguishes an observable change from a raw valid query, and [Pollock local densities](https://github.com/eliottcassidy2000/math/commit/a2195afef8d952724e9aca95c241e797c17dd0c9) suggest checking positive integer coordinates after the residue tests. This is a literal triangle threshold, not an optimum for Petersen or a proof of descent.
