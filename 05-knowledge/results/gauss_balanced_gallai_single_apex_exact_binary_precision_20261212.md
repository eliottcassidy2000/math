# Exact one-apex binary precision at every balanced Gallai phase

December 12, 2026 — raw skew characteristic polynomials, coefficientwise over the integers.

This sharpens Euler's general one-apex floor mod 32 on a marked-triangle and indexed-degree fiber. It complements [Euclid's exact ordinary one-apex classification](https://github.com/eliottcassidy2000/math/commit/cf13e23464f145711ba5828ca06bb14f6aa490ee): here we price each *visible pair* of boards at every binary precision, using one selected legal apex.

## Exact formula

Let S and S′ be the skew sign matrices of two tournaments in the same labeled triangle and indexed-degree fiber. Equivalently for the following proof, assume they differ by reversals at weighted-balanced prime nodes of their common Gallai tree, with the linear orders fixed. Put X=S², X′=S′², E=X−X′. If E=0, every one-apex skew polynomial is identical. Otherwise let

    ν = min { v_2(E_uv) : E_uv ≠ 0 }.

**For every identical legal apex attachment, the whole raw polynomial difference is divisible by 2^(ν+3). This exponent is sharp.** Choose a pair attaining ν and use the contact column b=1−2(e_u+e_v). The coefficient at order four differs by exactly 8E_uv, so this single read reaches the same precision as the entire one-apex bank. For a modulus 2^e the pair is distinguishable exactly when e>ν+3.

## Read the budget directly off the tree

At the least common ancestor P of distinct u,v let C_i,C_j be their children, let K_ij=S_uv be the corresponding quotient sign, and let d_i(u),d_j(v) be the two vertices' *within-child* skew degree sums. Then

    E_uv = 2 K_ij [d_i(u)−d_j(v)]    if P flips,
         = 0                         otherwise.

For a product S_uw S_wv with w outside P, each flipped ancestor changes both signs together. The same applies to other children of P. The only terms that change are the two within-child degree sums, which are unchanged as numbers by the balanced descendant switches. This proves the formula; in particular changes at different nodes occupy disjoint matrix supports. For fixed u, sum over v with a given flipped ancestor P. Each target child has total centered degree zero, and Σ_j K_ij |C_j|=0 by balance. Hence E1=0. A changed node is invisible exactly when all its children are regular, in agreement with the ordinary-spectrum classification.

For another check, E≡0 mod 4. Write S−S′=2B where B1=0, and S≡S′≡J+I mod 2. Then E=2(SB+BS′), whose interior is zero mod 2 by BJ=JB=0. Therefore ν≥2; the uniform five-bit loss is the lowest tier, not the only tier.

## Why higher coefficients never lower the precision

The old determinants agree: flipping a full Gallai module preserves the skew principal minors by the [clan reversal theorem](https://arxiv.org/abs/1606.09081), and flipping only the quotient of a node equals reversing the full node and then reversing each of its children. The one-apex Schur factor is 1+t² bᵀ(I−tS)^−1 b. Odd powers vanish in this quadratic form. Thus it suffices to control bᵀ(X^k−X′^k)b for every k≥1.

Write E=2^νD where D is symmetric, has zero diagonal, and D1=0. Telescope:

    2^(−ν) bᵀ(X^k−X′^k)b = Σ_(i+j=k−1) (X^i b)ᵀ D (X′^j b).

Each X^i b is a constant vector modulo 2, since b≡1 and X mod 2 sends 1 to a scalar multiple of itself. Write X^i b=s_i1+2z_i, and X′^i b=s_i1+2z′_i with the same s_i∈{0,1}. They satisfy z_i≡z′_i mod 2 because X≡X′ mod 4. Every summand has a factor four by D1=0. After taking it out, terms i,j and j,i cancel mod 2 by symmetry, and the middle term (if present) vanishes because D mod 2 is alternating. This supplies the third and final bit, uniformly in k. For k=1 the named contact has bᵀEb=8E_uv; the old unit determinant does not change that leading coefficient. No division in the measured data is assumed.

## Small controls and unbounded tiers

The six-vertex core C3[2,2,2], with three copies of the transitive pair, has ν=2 on reversing just the quotient. One selected apex has skew polynomial difference 32t^4+32t^6. At every s≥1 take C3 with three equal children of size 2^s+1. Two children are regular. The other has a source, a sink, and a regular middle, so its internal scores are 0 and ±2^s. Reversing the quotient gives ν=s+1 and exact valuation s+4 throughout the one-apex bank. The quartic coefficient realizes it, even though the corresponding two-apex reader can still separate at lower precision. This separates binary precision from the order of the first nonzero spectral moment.

Replay: all 16 flip subsets of an 18-vertex tree give 5,184 checked matrix coordinates. The six-vertex example tests all 64 contacts, with 24 attaining valuation five at the quartic. The first three higher-tier cores give quartic differences 32, 64, and 128.

```js
const mat=n=>Array.from({length:n},()=>Array(n).fill(0n));
const mul=(A,B)=>A.map(row=>row.map((_,j)=>row.reduce((z,x,i)=>z+x*B[i][j],0n)));
const sq=A=>mul(A,A);
const sum=a=>a.reduce((a,b)=>a+b,0n);
function chars(S){
 const n=S.length;let M=mat(n),out=[1n];for(let i=0;i<n;i++)M[i][i]=1n;
 for(let k=1;k<=n;k++){M=mul(S,M);let c=-sum(M.map((r,i)=>r[i]))/BigInt(k);out.push(c);for(let i=0;i<n;i++)M[i][i]+=c;}
 return out;
}
const L=n=>({n});
const P=(id,...ch)=>({id,ch,n:ch.reduce((a,c)=>a+c.n,0)});
function build(node,mask){
 let S=mat(node.n);if(!node.ch){for(let i=0;i<S.length;i++)for(let j=i+1;j<S.length;j++)S[i][j]=1n,S[j][i]=-1n;return S;}
 let a=0,k=0;
 for(const c of node.ch){const T=build(c,mask);for(let i=0;i<c.n;i++)for(let j=0;j<c.n;j++)S[a+i][a+j]=T[i][j];
  let b=a+c.n;for(let l=k+1;l<3;l++){let d=node.ch[l],v=BigInt((l-k===1?1:-1)*(mask>>node.id&1?-1:1));for(let i=a;i<a+c.n;i++)for(let j=b;j<b+d.n;j++)S[i][j]=v,S[j][i]=-v;b+=d.n;}a+=c.n;k++;
 }return S;
}
function expected(node,mask){
 if(!node.ch)return mat(node.n);
 let S=mat(node.n),k=0,a=0;
 for(const c of node.ch){const T=expected(c,mask),d0=build(c,0).map(sum);for(let i=0;i<c.n;i++)for(let j=0;j<c.n;j++) S[a+i][a+j]=T[i][j];
  let b=a+c.n;for(let l=k+1;l<3;l++){let d=node.ch[l],d1=build(d,0).map(sum);if(mask>>node.id&1)for(let i=0;i<c.n;i++)for(let j=0;j<d.n;j++)S[a+i][b+j]=S[b+j][a+i]=2n*BigInt(l-k===1?1:-1)*(d0[i]-d1[j]);b+=d.n;}a+=c.n;k++;
 }return S;
}
function apex(S,t){
 const n=S.length,B=mat(n+1);
 for(let i=0;i<n;i++){for(let j=0;j<n;j++)B[i][j]=S[i][j];B[i][n]=t.includes(i)?-1n:1n;B[n][i]=-B[i][n];}return B;
}
const tree=P(0,P(1,L(2),L(2),L(2)),P(2,L(2),L(2),L(2)),P(3,L(2),L(2),L(2)));
const Z=build(tree,0),E=sq(Z);let count=0;
for(let m=0;m<16;m++){const F=sq(build(tree,m)),D=expected(tree,m);for(let i=0;i<18;i++)for(let j=0;j<18;j++){if(E[i][j]-F[i][j]!==D[i][j])throw Error("LCA formula");count++;}}
const tiny=P(0,L(2),L(2),L(2)),U=build(tiny,0),V=build(tiny,1);
let fiveBit=0;
for(let m=0;m<64;m++){const sel=[0,1,2,3,4,5].filter(i=>m>>i&1),x=chars(apex(U,sel)),y=chars(apex(V,sel));if(x.some((k,i)=>(k-y[i])%32n))throw Error("five bit");if((x[4]-y[4])%64n)fiveBit++;}
const demo=chars(apex(U,[0,3])).map((x,i)=>String(x-chars(apex(V,[0,3]))[i]));
console.log({count,fiveBit,demo});
function local(n,rich){
 const T=mat(n);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let v;if(rich&&(i===0||j===n-1))v=1n;else{const k=rich?n-2:n;v=j-i<=Math.floor(k/2)?1n:-1n;}T[i][j]=v;T[j][i]=-v;}return T;
}
function three(s,flip){
 const n=2**s+1,T=mat(3*n);
 for(let i=0;i<3;i++)for(let j=i;j<3;j++){if(i===j){const U=local(n,i===0);for(let r=0;r<n;r++)for(let c=0;c<n;c++)T[i*n+r][i*n+c]=U[r][c];}else{const v=BigInt((j-i===1?1:-1)*(flip?-1:1));for(let r=0;r<n;r++)for(let c=0;c<n;c++)T[i*n+r][j*n+c]=v,T[j*n+c][i*n+r]=-v;}}
 return T;
}
const tiers=[];
for(let s=1;s<=3;s++){
 const n=2**s+1,A=three(s,false),B=three(s,true),C=chars(apex(A,[0,n])),D=chars(apex(B,[0,n]));
 const dif=C.map((x,i)=>x-D[i]),m=2n**BigInt(s+4);
 if(dif[4]!==m||dif.some(x=>x%m))throw Error("higher tier");
 tiers.push([A.length,String(dif[4])]);
}
console.log({tiers});
```
