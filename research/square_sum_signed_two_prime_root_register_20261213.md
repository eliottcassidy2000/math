# The exact signed-root register at 37 and 47

This refines [the unsigned joint square-contact theorem](square_sum_mordell_weil_joint_prime_register_20261213.md) on parents (1,6,11). At each of the four admissible unsigned residue pairs, there are 8 signed residue profiles at each prime locally. With roots required positive in the real interval, only **8 of the 64 pairs of signed profiles** survive the joint rational test. The 47-profile uniquely determines the 37-profile, while each surviving 37-profile allows two 47-profiles. All higher digits consistent with the corresponding local square-root lifts are independent once that pair of profiles is fixed.

Use the [signed halving map from the atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/41a8790d19281bf19396099b95d2a4a3fb317076/abstract-concepts/three-contact-mordell-weil-reduction-obstruction-mod37.md). Write a halving point as P=nG+T, T in E[2]. With P=(U,V), tangent L, and e_i=5,0,−5, its three signed roots at x=X(2P)−6 are
`r_i=L(e_i)/(U−e_i)`.
To verify the signs, in the atlas formula U=X(2P)+s₂ and V=s₃−s₁s₂; one has V/(U−e_i)=−(r_j+r_k) and tangent slope −s₁. Conversely the three formula values square to X(2P)−e_i by the tangent identity. They recover the atlas inverse on the nonsingular open set, which includes our relevant residue classes.

The real connected component needed for positive r_i is E(R)^0: the halving formula U=X(2P)+s₂ places a positive-root profile on the unbounded component. In each positive open interval for x the positive-root profile then specifies a nonempty open arc of that component. G=(−4,6) is on the other component, as are T=(0,0),(−5,0), whereas O,(5,0) are in E(R)^0. Thus choose n even for the second set of torsion representatives O,(5,0), and odd for (0,0),(−5,0). Evaluate 24 possible n and four torsion choices in the two finite groups, with this parity restriction. In each unsigned pair the surviving profiles number eight, and the marginal counts are four at 37 and eight at 47. The exact short replay is below. The joint formal step 24G from the unsigned theorem generates both formal kernels, preserves the real component, and gives simultaneous real density. The Hensel root branches are unique on the admitted residue balls. Thus this finite test is exhaustive at every higher precision, not just a statement of necessity modulo the two primes.

```js
const A={};
for(const p of [37,47]){
 const m=x=>(x%p+p)%p, inv=x=>{for(let i=1;i<p;i++)if(m(x*i)===1)return i;throw Error("inv")};
 const G=[m(-4),6], e=[5,0,-5], Ts=[null,[5,0],[0,0],[m(-5),0]];
 const add=(P,Q)=>{if(!P)return Q;if(!Q)return P;const [x,y]=P,[z,w]=Q;
  if(x===z&&m(y+w)===0)return null;
  const l=x===z?m((3*x*x-25)*inv(2*y)):m((w-y)*inv(z-x)), X=m(l*l-x-z);
  return [X,m(l*(x-X)-y)];};
 const D={};let Q=null;
 for(let n=0;n<24;n++){for(let t=0;t<4;t++){
  if((n%2)!==+(t>=2))continue;
  const P=add(Q,Ts[t]);if(!P||!P[1])continue;
  const [U,V]=P,l=m((3*U*U-25)*inv(2*V)),W=m(l*l-2*U);
  if(e.some(z=>m(W-z)===0))continue;
  const r=e.map(z=>m((V+l*(z-U))*inv(U-z)));
  if(r.some((a,i)=>m(a*a-W+e[i])))throw Error("root");
  D[n+","+t]=[m(W-6),r.join(",")];
 }Q=add(Q,G);}
 if(Q!==null)throw Error("period");
 A[p]=D;
}
const F={};
for(const k in A[37])if(A[47][k]){
 const [a,r]=A[37][k],[b,s]=A[47][k];
 (F[a+":"+b]??=[]).push([r,s]);
}
if(Object.keys(F).sort().join()!=="27:26,27:3,27:31,27:6")throw Error("labels");
for(const L of Object.values(F)){
 const R=new Set(L.map(a=>a[0])), S=new Set(L.map(a=>a[1]));
 if(L.length!==8||R.size!==4||S.size!==8||[...R].some(r=>L.filter(a=>a[0]===r).length!==2))throw Error("sign profiles");
}
```

The issue is not a sign convention. It is a finite dependence between root profiles at two different primes, even though the higher formal coordinates can vary separately and positive real ranks remain free.
