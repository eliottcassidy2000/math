# The physical Steiner reserve has one exact mod-961 center charge

This lifts the [index-279 signed distance seam](https://github.com/eliottcassidy2000/math/blob/ee5e0ab7d2a34df584163ff66b2e7278c11568f3/research/tournament-31-named-residual-circulant-two-prime-seam.md) using the actual named [930 physical triangles](https://github.com/eliottcassidy2000/math/blob/64e034052524c7c60357b85ed38e0f6f44eb5157/research/tournament-31-physical-reserve-translation-only.md), not their multiplier quotient. With progression triangles prescribed, the exact signed **31-primary** completion obstruction is now a single residue modulo **961**. The old distance charge is its reduction modulo 31. Pair-disjoint completion over {0,1} is still open.

## Physical matrix

An edge is (d,c), undirected distance d in 1…15 and midpoint c modulo 31. Translation is z, so legal-triangle incidence is a 15×15 matrix A(z) over Z[z]/(z³¹−1). A representative contributes zᶜ in row d for each of its three edges. In lexicographic column order the representatives with lexicographically least translate containing zero are:

`0,1,22; 0,1,24; 0,1,28; 0,2,25; 0,10,18; 0,11,13; 0,11,16; 0,11,17; 0,12,16; 0,12,17; 0,14,16; 0,18,25; 0,19,28; 0,21,28; 0,22,27`.

Put F=det A. The replay below gives F(1)=279 mod 961 and F(32)=403 mod 961, hence F′(1)=4 mod 31. Consequently the unique root lifting 1 is s=652=1+31·21 modulo 961; s³¹=1 there. The reduction A(1) is the prior distance matrix, of rank 14 mod 31.

The full 465×465 integer matrix B has determinant the product of F over all 31st roots of unity (diagonalize translation over a characteristic-zero splitting field). The term F(1) has 31-adic valuation 1. At each nontrivial ζ, v₃₁(ζ−1)=1/30. Taylor expansion gives v₃₁(F(ζ))=1/30 because the derivative is a unit, the constant has valuation 1, and higher terms have valuation at least 2/30. Thus the 31-primary cokernel has order 31². Directly checking W A(s)=0 with W₁=1 gives a surjection from that cokernel onto Z/961, proving it is cyclic and this is the whole 31-primary obstruction. This does not price other primes or positivity.

## The placement equation

In increasing distance order the lifted row is
`1, 469, 324, 853, 470, 87, 369, 219, 289, 516, 142, 813, 629, 670, 690`.
The all-pairs target gives zero, since Σ sᶜ≡31 mod 961 and Σ W_d≡0 mod 31. A progression with center c and repeated distance d contributes C_d·sᶜ, with
`471, 830, 735, 3, 495, 26, 447, 167, 246, 213, 573, 73, 767, 703, 420`
in increasing d. Indeed the two short-edge midpoints are c±d/2 and the long-edge midpoint is c. The modulus-31 reduction is C_d=6d²²; the centered charge comes from the same legal-orbit left kernel as the old distance test.

For any fixed inventory that passes mod 31, the physical test is the single affine equation
`Σ C_d + 31·21 Σ C_d c ≡ 0 (mod 961)`.
Every coefficient of a center after division by 31 is nonzero modulo 31. Thus any four centers in a passing five-progression inventory **force one and only one** fifth center, irrespective of pair collisions. For labeled centers this reduces 31⁵ trials to 31⁴ before any physical conflict tests. The rule is translation-invariant on passing inventories because their total old charge is zero. It is not a multiplier quotient of physical candidates, nor an existence claim.

## Exact replay (JavaScript)

```js
const T=[[0,1,22],[0,1,24],[0,1,28],[0,2,25],[0,10,18],[0,11,13],[0,11,16],[0,11,17],[0,12,16],[0,12,17],[0,14,16],[0,18,25],[0,19,28],[0,21,28],[0,22,27]];
const W=[1,469,324,853,470,87,369,219,289,516,142,813,629,670,690], C=[471,830,735,3,495,26,447,167,246,213,573,73,767,703,420], Q=961;
const mod=(x,m=Q)=>(x%m+m)%m;
function pow(x,a,m=Q){let z=1;while(a-->0)z=mod(z*x,m);return z;}
const mid=(x,y)=>mod(16*(x+y),31);
const dist=(x)=>Math.min(mod(x,31),mod(-x,31));
const E=T.map(([a,b,c])=>[[a,b],[a,c],[b,c]].map(([x,y])=>[dist(x-y),mid(x,y)]));
function A(z){return W.map((_,i)=>E.map(e=>mod(e.reduce((t,[d,c])=>t+(d===i+1?pow(z,c):0),0))));}
function det(B) {
  let X=B.map(r=>r.slice()), out=1;
  for(let i=0;i<15;i++){
    let j=X.findIndex((r,k)=>k>=i&&r[i]%31);
    if(j<0){if(i!==14)throw Error("distance rank");return mod(out*X[i][i]);}
    if(j!==i){[X[j],X[i]]=[X[i],X[j]];out=-out;}
    const h=X[i][i],inv=pow(h,929);
    out=mod(out*h);
    for(let j=i+1;j<15;j++){
      const v=mod(X[j][i]*inv);
      for(let k=i;k<15;k++) X[j][k]=mod(X[j][k]-v*X[i][k]);
    }
  }
  return out;
}
const s=652, assert=(p)=>{if(!p)throw Error("mismatch");};
assert(det(A(1))===279 && det(A(32))===403);
assert(det(A(s))===0 && pow(s,31)===1);
const B=A(s);for(let j=0;j<15;j++)assert(!mod(W.reduce((t,w,i)=>t+w*B[i][j],0)));
assert(!mod(31*W.reduce((a,b)=>a+b,0)));
for(let d=1;d<=15;d++){
 const h=mod(16*d,31);
 assert(C[d-1]===mod(W[d-1]*(pow(s,h)+pow(s,mod(-h,31)))+W[dist(2*d)-1]));
 assert(mod(C[d-1],31)===mod(6*pow(d,22,31),31));
}
```

For provenance, translate and remove the 115 starters in the linked physical-reserve replay, then restrict to non-progressions: their 15 orbit representatives are exactly T. Changing a representative multiplies its column by a power of z, so the physical cokernel and evaluation test do not depend on that choice.

## Exact progression-only placement census

Fix the first **labeled** center at 0 to quotient by translations, and use the affine equation to force the fifth. The three remaining centers cost at most 31³ trials per inventory, less after collision checks. On the 378 sorted distance lists there are between **17,550 and 27,869** ordered collision-free center assignments up to translation, with the extremes realized for example at (1,1,1,10,15) and (10,11,12,13,15). Repeated distances are still labeled slots in the census; divide a list's count by the product of multiplicity factorials to count physical progression placements modulo translation. The translation action on a five-element set of triangles is free (31 is prime). This completes only the **five-progression prefix**, not the other 150 triangles.

The collision check is exact: for each shared distance, equate the two edge midpoints. Equal distances d=e forbid at most three center differences {0,±d}; distinct distances forbid two if one is the other's doubled undirected distance, and zero otherwise. An independent analytical lower bound follows by a union bound on the center hyperplane: the difference of any two centers is uniform there (and remains uniform with first center fixed, since all remaining coefficients are units and there are at least two other free labels). The largest forbidden-difference sum among the 378 inventories is 15, so at least 16·31³/31=15,376 normalized assignments pass in every inventory. The exact replay sharpens this to 17,550.

Append this to the arithmetic replay:

```js
const M=x=>mod(x,31),ids=Array.from({length:31},(_,i)=>i);
const off=d=>[[d,M(16*d)],[d,M(-16*d)],[dist(2*d),0]], inv=[];
for(let x=1;x<31;x++)inv[x]=ids.find(y=>M(x*y)===1);
const census={},out=[];
function test(v){let sum=v.reduce((s,d)=>s+C[d-1],0);if(sum%31)return;const F=v.map(d=>off(d));const B=v.map((_,i)=>v.map((_,j)=>F[i].reduce((m,[d,c])=>F[j].reduce((m,[e,f])=>e===d?(m|(1<<M(c-f))):m,m),0)));const w=v.map(d=>M(21*C[d-1])), k=inv[w[4]];let n=0,s0=M(-k*sum/31),s1=M(-k*w[1]),s2=M(-k*w[2]),s3=M(-k*w[3]);for(let x=0;x<31;x++){if((B[0][1]>>>x)&1)continue;for(let y=0;y<31;y++){if(((B[0][2]>>>y)|(B[1][2]>>>M(y-x)))&1)continue;for(let z=0;z<31;z++){if(((B[0][3]>>>z)|(B[1][3]>>>M(z-x))|(B[2][3]>>>M(z-y)))&1)continue;let u=M(s0+s1*x+s2*y+s3*z);if(((B[0][4]>>>u)|(B[1][4]>>>M(u-x))|(B[2][4]>>>M(u-y))|(B[3][4]>>>M(u-z)))&1)continue;n++;}}}out.push({v,n});census[n]=(census[n]??0)+1;}
function rec(v){if(v.length===5){test(v);return;}for(let d=v.at(-1)||1;d<=15;d++)rec([...v,d]);}
rec([]);
for(const {v,n} of out)census[n]=(census[n]??0)+1;
assert(out.length===378 && JSON.stringify(census)==="{\"17550\":15,\"19656\":15,\"20358\":15,\"21224\":15,\"21341\":1,\"21345\":2,\"21762\":15,\"21924\":15,\"21982\":30,\"23436\":30,\"23498\":15,\"23548\":15,\"24304\":30,\"26071\":30,\"26908\":75,\"27869\":60}");
```
