# Additive seam: signed clique caps and rectangle cancellation close ranks 14–17

For a covector z[x] at each x in F₂^r, mark xy bad when (z[x]+z[y])·(x+y)=0. Write q=2^r and M₀(q)=q(q/8−1)/2. The exact unrestricted minimum is M₀ at all four sizes below, and every minimizing mask has eight parallel affine (r−3)-flats, with bad edges exactly within the flats.

| Rows | Exact minimum | Proven floor for a strictly larger total |
| ---: | ---: | ---: |
| 16,384 | 16,769,024 | 16,774,188 |
| 32,768 | 67,092,480 | 67,104,768 (attained) |
| 65,536 | 268,402,688 | 268,423,168 |
| 131,072 | 1,073,676,288 | 1,073,700,864 |

The key is to feed back *post-minimum* floors at each rank. Combining [Shannon's signed polar caps](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) and the [coupled rectangle degree bound](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/research/additive_seam_8192_coupled_transverse_degree_floor_20261213.md) first at rank 12 raises the input to rank 13, and so on. This strengthens the independent [rank-14 closure using the rank-13 gap](https://github.com/eliottcassidy2000/math/blob/fb0f3d3381d7a53353a495d6ed593d9422a1a752/research/additive_seam_exact_16384_coupled_signed_caps_20261213.md).

## Certificate at ranks 12 through 14

Assume there is no optimal affine half and every half has cost at least H. Write M for the cost and m_d for the number of bad pairs in nonzero direction d. One has m_d≤M−4H by averaging the hyperplanes whose normal does not annihilate d. The direction triangle inequality gives m_(d+e)≥m_d+m_e−q/2. The signed-fiber clique recurrence supplies M≥f(m_d).

Fix a ceiling B. In the three cases below the allowed counts have two bands [0,s] and [l,v]. There must be a high direction, since s(q−1)<4H≤M. The high directions together with zero form a subspace U since 2l−q/2>s. With u=|U| and b=u−1 the possible sizes satisfy v b+s(q−u)≥4H+l and l b≤B. Let z be the mean high-direction count, X=M−bz, and N=q(q/u−1). Fermat's adjacent-pair cancellation and the balanced-slot convex bound give
```
g(X) = X−S_N(X)/b ≥ mean p(m_d),
S_N(X) = k(2X−N(k+1)/2), k=floor(2X/N),
p(t)=t(q−2t)(1−u/q)/2.
```
The right side is bounded below by the chord L(z) through p(l) and p(v). In the relevant range g is increasing, so a necessary condition is g(B−bz)−L(z)≥0. As a function of Y=B−bz this difference is decreasing: its slope is 1−2k/b+L'/b, with L'<−b. Thus it is at most its endpoint value at z=v. The replay checks that each of those endpoints is strictly negative. Both slope inequalities and endpoint signs are checked after scaling away denominators.

| Rank | H | Excluded through B | New floor with no optimal half |
| ---: | ---: | ---: | ---: |
| 12 | 261,358 | 1,047,118 | 1,047,120 |
| 13 | 1,047,120 | 4,191,856 | 4,191,858 |
| 14 | 4,191,858 | 16,774,186 | 16,774,188 |

All totals are even: each affine plane has even bad-edge parity and each edge is in an odd number of planes. In the branch containing an optimal half, the [rigid-half join](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) gives M₀ with eight parallel flats, and the [one-row gap argument](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) gives at least M₀+3q/8 for a strict departure and attains it by editing one covector. That proof depends only on the fiber size being a power of two at least four: pairwise affine distances and the eight-phase nearest codeword give the common matched baseline, after which fewer than three edits cannot cost less than one. Thus the floors in the first three rows can be fed forward: each is below the corresponding matched-half gap. The rank-14 floor exceeds the construction, forcing the rigid branch at the minimum.

## Rank 15 and two more ranks by incidence alone

With H=16,774,188, the ordinary signed half recurrence already gives 67,108,182 if every half is nonoptimal at rank 15. That exceeds both the construction and the attained matched-half next total 67,104,768.

For any q rows, averaging every affine hyperplane gives M≥4H(q−1)/(q−2) if there is no optimal half, because an edge is inside exactly q/2−1 affine hyperplanes out of 2(q−1). Rounding up to even and taking the smaller of this floor and the matched-half floor yields the two further post-minimum floors in the table. Both no-optimal-half floors exceed the constructions, so the rigidity argument applies again. This last averaging step alone does not settle the 262,144-row case.

## JavaScript replay

```js

const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}


function certify(r,H,B){
 const q=2**r,h=B-4*H,f=model(r).f,band=[];
 for(let m=0;m<=h;m++)if(f(m)<=B){if(band.at(-1)?.[1]===m-1)band.at(-1)[1]=m;else band.push([m,m]);}
 if(band.length!==2||band[0][0]!==0)throw Error("bands");
 const s=band[0][1],l=band[1][0],v=band[1][1];
 if(s*(q-1)>=4*H||2*l-q/2<=s)throw Error("closure");
 const rows=[];
 for(let u=2;u<=q;u*=2){
  const b=u-1;if(v*b+s*(q-u)<4*H+l||l*b>B)continue;
  const N=q*(q/u-1),xmin=B-b*v,xmax=B-b*l;
  const p4=m=>2*m*(q-2*m)*(q-u)/q;
  const k=Math.floor(2*xmin/N),S=k*(2*xmin-N*(k+1)/2);
  const margin=4*b*xmin-4*S-b*p4(v);
  if(xmin<0||2*Math.floor(2*xmax/N)>=b||p4(v)-p4(l)>=-4*b*(v-l)||margin>=0)throw Error([u,margin]);
  rows.push([u,margin]);
 }
 return {r,H,B,band,rows};
}
const out=[certify(12,261358,1047118),certify(13,1047120,4191856),certify(14,4191858,16774186)];
const raw15=floor(15,16774188);
const signatures=out.map(o=>[o.band,o.rows]);
const expected=[[[[0,193],[1457,1686]],[[256,-1238695],[512,-721138862]]],[[[0,387],[2895,3376]],[[512,-2195520],[1024,-5755540224]]],[[[0,775],[5752,6754]],[[1024,-20135647],[2048,-46033864862]]]];
if(JSON.stringify(signatures)!==JSON.stringify(expected)||raw15!==67108182)throw Error("cascade");
const opt=q=>q*(q/8-1)/2;
let H=67104768;
const chain=[];
for(let r=16;r<=17;r++){
 const q=2**r,M=opt(q),L=2*Math.ceil((4*H+Math.ceil(4*H/(q-2)))/2);
 if(L<=M)throw Error("average");
 H=Math.min(L,M+3*q/8);
 chain.push([q,M,H]);
}
if(JSON.stringify(chain)!=="[[65536,268402688,268423168],[131072,1073676288,1073700864]]")throw Error(chain);

```
