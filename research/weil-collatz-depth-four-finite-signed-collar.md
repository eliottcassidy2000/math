# At four generations the finite collar splits the signed rails again

For a full depth-four inverse tree of 31 distinct positive odd sites prime to 3, the plus rail has unattained infimum **32768/27**, and the minus rail has attained minimum **107755/89**, at root 133. Both have the same limiting width 32768/27, from the [slope dynamic program](https://github.com/eliottcassidy2000/math/blob/0da2be212d71d882917058e518c88957c51e78e8/research/weil-collatz-eligible-binary-tree-optimal-limiting-collars-depth-six.md). These are eligible marked inverse trees, not cycles.

## Excluding all other slope rectangles

For each site write its numerator as 2^H z−σ C over 3^d, for sign σ and root z. The relative correction to its slope is at most 1/2+3/4+9/8+27/16=65/16, since all edge exponents are at least one. Each rail's ordinary collar is therefore at least its slope collar times (1−65/(16z)): on the plus rail compare the top-slope site's lower bound to the bottom-slope site's uncorrected height; for the minus rail use 1/(1+t)>=1−t.

Slope ratios are 2^a3^b with |b|<=4. For each b the smallest member above 32768/27 is obtained by checking the first power of two above the scaled threshold. The least of these is 1296. For z>=65 a slope ratio of at least 1296 therefore gives an ordinary ratio at least 1215>32768/27. For odd z<65 the replay rules out any tree with ordinary ratio <=32768/27, by ranging over its possible least site and recursively checking two distinct eligible children in the allowed interval. Allowing coincidences in this exclusion only weakens it.

A limiting ratio 32768/27 requires the two extreme slope depths to differ by three, by unique factorization. Since the minimum slope is at most one, it is either the root slope or the depth-one slope with exponent one. In numerator units 1/81 these floors are 81 or 54. Enumerating the corresponding rectangles finds 279 residue-stencil pairs, all at floor 54. This small enumeration is after the slope dynamic program eliminated every lower slope ratio.

## Exact signed test

For each stencil compare the actual sites with minimum and maximum *slopes*, using the extreme affine offsets among tied slopes. The quotient so obtained is a lower bound on the actual collar even if some other site changes the finite extrema. On the plus rail this lower bound is above 32768/27 for every stencil and eligible root, so the infinite-root limiting construction gives the unattained infimum. For the minus rail, quotients below the limit increase with z, so test the first positive odd root in each reflected residue class. The best lower bound over all stencils is attained at 133: the exact smallest and largest actual sites there are 89 and 107755, and all 31 sites are distinct. Therefore no uninspected crossing of interior affine functions can lower the result.

This uses the [signed collar compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/e8785705eb31668f0acfb5b5fb56b0c7cbeefb10/concepts/same-address-descent/signed-finite-tree-collar-compiler.md) to reflect the root residue, the [signed interval result](https://github.com/eliottcassidy2000/math/blob/4bcb379630a49b4bfc70f0743d057abb68c64548/research/hardy-collatz-critical-interval-collar-signed-largest-gap.md) for the separate role of affine time order, and the [height envelope card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) to distinguish a real limiting ratio from an attained integer size. Unlike the path criterion, the fork can have tied slopes at the top, so there is no reason both rails must approach from opposite sides for every stencil.

## Exact replay

```js
const Pu=[1,3,9,27,81,243],R=32768/27;let table=[];
function enumTree(d,H,v,L,U){
 const q=2**H*Pu[4-d];
 if(q<L||q>U||v%3===0)return [];
 if(d===4)return [[]];
 let c=[];
 for(let a=1;2**(H+a)*Pu[3-d]<=U;a++){
  let t=2**a*v-1;if(t%3!==0)continue;
  const X=enumTree(d+1,H+a,t/3%Pu[4-d],L,U);
  if(X.length)c.push([a,X]);
 }
 let out=[];
 for(let i=0;i<c.length;i++)for(let j=i+1;j<c.length;j++)for(const x of c[i][1])for(const y of c[j][1])out.push([[c[i][0],x],[c[j][0],y]]);
 return out;
}
for(let L of [27,54,81]){
 if((L*32768)%27)continue;
 let U=L*32768/27;
 for(let z=1;z<243;z++)for(let t of enumTree(0,0,z,L,U))table.push([L,U,z,t]);
}
function vs(T){let a=[];function walk(t,H,C,d){a.push([2**H*Pu[4-d],C*Pu[4-d]]);for(let [e,x] of t)walk(x,H+e,2**e*C+Pu[d],d+1)}walk(T,0,0,0);return a;}
const side=[];
for(const [L,U,z,t] of table){
 const A=vs(t),low=A.filter(x=>x[0]===L).map(x=>x[1]),hi=A.filter(x=>x[0]===U).map(x=>x[1]);
 for(let s of [1,-1]){
  const lc=s===1?Math.max(...low):Math.min(...low),hc=s===1?Math.min(...hi):Math.max(...hi);
  const D=s*(U*lc-L*hc);
  side.push([s,L,U,z,D,lc,hc]);
 }
}
let small=[];
function feasible(v,S,m,d=0){
 if(v<m||27*v>32768*m||v%3===0)return false;
 if(d===4)return true;
 let n=0;
 for(let u=2;27*(u*v-S)<=3*32768*m;u*=2){let x=u*v-S;if(x%3===0&&feasible(x/3,S,m,d+1)&&++n===2)return true;}
 return false;
}
for(let S of [1,-1])for(let z=1;z<65;z+=2)for(let m=1;m<=z;m+=2)if(feasible(z,S,m))small.push([S,z,m]);
let best=null,win=null;
for(const [L,U,r,T] of table){
 const A=vs(T),z0=(243-r)%243;let z=z0%2?z0:z0+243;
 const ls=A.filter(x=>x[0]===L), hs=A.filter(x=>x[0]===U);
 const A0=L*z+Math.min(...ls.map(x=>x[1])), B0=U*z+Math.max(...hs.map(x=>x[1]));
 if(27*B0>=32768*A0)continue;
 if(!best||B0*best[1]<best[0]*A0){best=[B0,A0];win=[z,r,T,A.map(([u,v])=>(u*z+v)/81)];}
}
if(table.length!==279||small.length||side.some(x=>x[0]===1&&x[4]<=0))throw Error("stencil exclusion");
if(String(best)!=="8728155,7209"||win[0]!==133)throw Error("optimum");
const V=win[3];
if(new Set(V).size!==31||V.some(v=>v%2!==1||v%3===0)||Math.min(...V)!==89||Math.max(...V)!==107755)
 throw Error("witness");
```
