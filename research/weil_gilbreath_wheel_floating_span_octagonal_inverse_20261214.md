# Floating-span wheel inverse: two parity slices, no span search

Gauss's [fixed-span Pareto inverse](https://github.com/eliottcassidy2000/math/blob/004e7ca3ede890dde810b81df697f1ed88a4d374/research/gilbreath_wheel_chain_pareto_and_symbolic_radius_inverse_20261214.md) and Euler's [disjoint fixed-span envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/e5d02f95b85a0b811a1383e113fcaa9912981fb4/cards/marked-ray-escape/gilbreath-symbolic-wheel-inverse-disjoint-spans.md) pin exact landmark lengths. Keep one span *floating* in an integer window and simultaneously constrain a two-sided signed comparison change. There is still an inverse with arithmetic-operation count independent of the numerical span, input heights, and first radius. The DP dependence on the **numerical** wheel W remains.

## Exact terminal projection

Let d_j be positive integer half-gaps, perturbations e_j integral, d_j+e_j≥1, |e_j|≤k. Keep the previously used separate plus and minus marks s_j∈{−1,+1}. Let Z constrain the total perturbation sum(e_j) and H constrain the signed perturbation sum(s_j e_j), both closed integer intervals. At all observed prefixes, test the actual offset h_j+2 sum(e_i) modulo W against chosen missed residues. One can additionally filter endpoints by the residue of the span; this is known from the two rails before any geometric projection.

For each retained state, achievable plus and minus totals are independent progressions. Write them as x+Wi, y+Wj for i∈[L,U], j∈[M,V] with x,y fixed residues. Round the two requested bands into these rails: [A,B] for z=i+j and [C,D] for h=i−j. Explicitly, round inwards after subtracting x+y from Z or x−y from H and dividing by W.

Fix parity a∈{0,1}. Round C up and D down to that parity, giving c,d; discard if c>d. The exact possible z on this parity is
```
 max(A,L+M,2L-d,2M+c) <= z <= min(B,U+V,2U-c,2V+d),
 z = a (mod 2).
```
In particular compute all possible landmark spans without checking them one by one. To prove it, at fixed z the feasible h with parity z runs from max(2L−z,z−2V) to min(2U−z,z−2M) in steps of 2. It is nonempty exactly when z∈[L+M,U+V]. Intersect with [c,d] on the same rail. Each of its two lower endpoint tests against the band and each upper endpoint test yields precisely one of the four extra inequalities above. Recover a witness by choosing h in the retained intersection, using i=(z+h)/2 and j=(z−h)/2, then distributing each total back down its original progression intervals. Same-lower-sums Pareto dominance survives both upper targets: a dominating rectangle contains the entire previous rectangle, including all points inside the two-sided bands.

A single interval summary would be wrong even on a 2×2 board: i,j∈[0,1] and h=0 permit z=0 and 2 but not 1. Think of x+y and x−y as the two diagonal reads of the marked binary matrix, not interchangeable totals.

## Magnitude-free inverse

Use k=Wq+W−1 for the largest radius in each block. Every single-driver residue is available at this phase (0,…,W−1 all physically feasible). Split q into at most r+1 sectors, where r is the number of drivers, at the lower-positivity saturation radii. In each sector and layer the four endpoint slopes, measured in W units, depend only on the sign groups and sector, and are common to every path. All prefix phases, same-lower grouping, and Pareto comparisons are constant in that sector. Run the DP only at its first q.

Now also separate q by parity. Putting z=2t+a turns the displayed intersection into four lower and four upper integers for t. Since every endpoint slope is integral, their ceil/floor roundings are affine in the new radius-block index (which advances q in steps of 2). For each state, radius parity and span parity, check the 16 lower-versus-upper inequalities symbolically. Each lower bound is nonincreasing and each upper bound nondecreasing (the original boxes expand), so they give a first acceptable block or a flat impossibility. Take the least across states/sectors and allowed missed-residue choices. In the winning block, ordinary monotone bisection finds the first physical radius in O(log W) DP calls. Backtracking at the winning k gives the witness. No right branch or long span is searched by magnitude. Disjoint-span *envelope* work handles a different setting with all span values fixed; this claim does not solve overlapping floating windows.

## Replay on a true alternating-prime panel

Take the actual consecutive-prime block 97,101,103,107,109,113 from [Hardy's two-level wheel test](https://github.com/eliottcassidy2000/math/blob/909800c14a1dfac6198d601267a6063f9994175b/research/hardy_decimal_mirror_100_gilbreath_alternating_gap_wheel_20261214.md), with half-gaps (2,1,2,1,2) and alternating comparison signs (+,−,+,−,+). The comparison here is the marked alternating linear read, not a full Gilbreath cone sign. For wheel primes 3 and 5, allowing all missed residues compatible with the initial offset gives these exact minima. Each bound has an actual attaining consecutive-prime witness, verified by testing every integer between its endpoints.

| Z (total half-span change) | H (signed change) | min radius | attaining consecutive primes |
|---|---|---:|---|
| [1,3] | [1,2] | 1 | 67,71,73,79,83,89 |
| [1,3] | [2,3] | 3 | 1471,1481,1483,1487,1489,1493 |
| [2,4] | [2,3] | 1 | 2333,2339,2341,2347,2351,2357 |

Because these witnesses are above 5, the wheel lower bound is necessary for them and is attained. The verification does not extend to all boards or estimate the length of parity runs on the genuine prime tape. This explicitly separates endpoint arithmetic (Hardy's arc), geometric invertibility versus recovery of a protected mark ([post-contact Pascal star](https://github.com/eliottcassidy2000/math/blob/44d149122f528aec77f0183f4eaca3134b8bf80c/research/heraclitus_gilbreath_post_contact_pascal_star_smith_recovery_20261214.md)), and the older [marked-center two-sheet test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-periodic-core-from-one-marked-center.md). In this proof the protected mark is the two-sheet parity; invertible real diagonals alone lose it.

## Standalone finite replay (JavaScript)

```js
const mod=(a,m)=>((a%m)+m)%m;
function states(ds,ss,W,allow,k) {
 let A=[[0,0,0,0]],p=0;
 for(let i=0;i<ds.length;i++){
   p+=2*ds[i]; const H=new Map(), b=Math.max(-k,1-ds[i]);
   for(const a of A)for(let r=0;r<W;r++){
     const l=b+mod(r-b,W),u=k-mod(k-r,W);if(l>u)continue;
     const c=a.slice(),j=ss[i]>0?0:2;c[j]+=l;c[j+1]+=u;if(!allow(mod(p+2*(c[0]+c[2]),W)))continue;
     const tag=c[0]+','+c[2],g=H.get(tag)||[];
     if(g.some(h=>h[1]>=c[1]&&h[3]>=c[3]))continue;
     H.set(tag,g.filter(h=>h[1]>c[1]||h[3]>c[3]).concat([c]));
   }
   A=[...H.values()].flat();
 }
 return A;
}
function bounds(a,W,Z,D){
 const [xp,Xp,yp,Yp]=a, x=mod(xp,W),y=mod(yp,W);
 const L=(xp-x)/W,U=(Xp-x)/W,M=(yp-y)/W,V=(Yp-y)/W;
 const [zl,zh]=[Math.ceil((Z[0]-x-y)/W),Math.floor((Z[1]-x-y)/W)];
 const [dl,dh]=[Math.ceil((D[0]-x+y)/W),Math.floor((D[1]-x+y)/W)];
 let B=[];
 for(let e=0;e<2;e++){
  const  d=dl+mod(e-dl,2),h=dh-mod(dh-e,2);if(d>h)continue;
  const lo=[zl,L+M,2*L-h,2*M+d],hi=[zh,U+V,2*U-d,2*V+h];
  B.push([lo.map(v=>Math.ceil((v-e)/2)),hi.map(v=>Math.floor((v-e)/2))]);
 }
 return B;
}
function works(a,W,Z,D){return bounds(a,W,Z,D).some(([l,u])=>Math.max(...l)<=Math.min(...u));}
function first(ds,ss,W,allow,Z,D){
 if(!allow(0))return Infinity;
 // Endpoints of all useful positive widths are at most initial total plus Z[1].
 const n=ds.length, maxK=Math.max(0,...ds.map(x=>x-1),ds.reduce((a,b)=>a+b,0)+Z[1]),Q=Math.floor(maxK/W)+1;
 const cuts=[...new Set([0,Q,...ds.map(d=>Math.max(0,Math.ceil((d-W)/W))).filter(q=>q<Q)])].sort((a,b)=>a-b);
 for(let i=0;i<cuts.length-1;i++){
  let a=cuts[i],b=cuts[i+1],k=W*a+W-1,best=Infinity;
  let slope=[0,0,0,0];
  for(let j=0;j<n;j++){let v=ss[j]>0?0:2;slope[v]-=ds[j]-1>k?W:0;slope[v+1]+=W;}
  for(const base of states(ds,ss,W,allow,k))for(let f=0;f<2;f++){
   if(a+f>=b)continue;
   const v=base.map((h,i)=>h+f*slope[i]),w=v.map((h,i)=>h+2*slope[i]);
   const A=bounds(v,W,Z,D),B=bounds(w,W,Z,D);
   for(let e=0;e<A.length;e++){
    let q=0;
    for(let l=0;l<4;l++)for(let h=0;h<4;h++){
     const gap=A[e][0][l]-A[e][1][h];
     if(gap>0){const rate=(B[e][1][h]-B[e][0][l])-(A[e][1][h]-A[e][0][l]);q=Math.max(q,rate?Math.ceil(gap/rate):Infinity);}
    }
    if(a+f+2*q<b)best=Math.min(best,a+f+2*q);
   }
  }
  if(best!==Infinity){
   let l=W*best,h=l+W-1;
   while(l<h){const m=Math.floor((l+h)/2);if(states(ds,ss,W,allow,m).some(a=>works(a,W,Z,D)))h=m;else l=m+1;}
   return l;
  }
 }
 return Infinity;
}
function brute(ds,ss,W,allow,Z,D){
 if(!allow(0))return Infinity;
 let best=Infinity,end=ds.reduce((a,b)=>a+b,0)+Z[1];
 function rec(i,z,t,k,p,used){
  if(k>=best)return;
  if(i===ds.length){if(z>=Z[0]&&z<=Z[1]&&t>=D[0]&&t<=D[1])best=k;return;}
  p+=2*ds[i];
  for(let d=1;d<=end-used-(ds.length-i-1);d++){const e=d-ds[i], zz=z+e;if(allow(mod(p+2*zz,W)))rec(i+1,zz,t+ss[i]*e,Math.max(k,Math.abs(e)),p,used+d);}
 }
 rec(0,0,0,0,0,0);return best;
}
let seed=312;const R=n=>(((seed=(Math.imul(1664525,seed)+1013904223)>>>0)>>>5)%n);
for(let j=0;j<2048;j++){
 const n=2+R(4), W=[3,5,7,15][R(4)], d=Array.from({length:n},()=>1+R(6)),s=d.map(()=>R(2)?1:-1);
 const a=R(W),b=R(5),allow=x=> (W!==15?x!==a:x%3!==a%3&&x%5!==b);
 const low=R(13)-10, high=R(13)-5,Z=[low,low+R(7)],D=[high,high+R(11)];
 const u=first(d,s,W,allow,Z,D),v=brute(d,s,W,allow,Z,D);
 if(u!==v)throw Error(JSON.stringify({d,s,W,a,b,Z,D,u,v}));
}

const g=[2,1,2,1,2],s=[1,-1,1,-1,1], witnesses=[
[[1,3],[1,2],1,[67,71,73,79,83,89]],
[[1,3],[2,3],3,[1471,1481,1483,1487,1489,1493]],
[[2,4],[2,3],1,[2333,2339,2341,2347,2351,2357]]];
const prime=n=>n>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(p=>n%p!==0);
for(const [Z,D,k,P] of witnesses){
 let radius=Infinity;
 for(let a=1;a<3;a++)for(let b=1;b<5;b++)radius=Math.min(radius,first(g,s,15,x=>x%3!==a&&x%5!==b,Z,D));
 const v=g.map((h,i)=>(P[i+1]-P[i])/2-h);
 const z=v.reduce((a,b)=>a+b,0),d=v.reduce((a,b,i)=>a+b*s[i],0);
 if(radius!==k||Math.max(...v.map(Math.abs))!==k||z<Z[0]||z>Z[1]||d<D[0]||d>D[1])throw Error("witness");
 const all=[];for(let q=P[0];q<=P.at(-1);q++)if(prime(q))all.push(q);
 if(all.join()!==P.join())throw Error("consecutivity");
}

console.log("2048 exact compositions; three actual consecutive-prime witnesses");
```
