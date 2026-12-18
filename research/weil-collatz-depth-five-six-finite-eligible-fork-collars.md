# At depth five neither rail attains the fork limit; at depth six both do better

For a full binary tree of distinct positive eligible odd sites (prime to 3), the ordinary max/min collar obeys:

| Depth | Plus rail | Minus rail |
|---|---|---|
| 5 (63 sites) | 524288/81, infimum not attained | 524288/81, infimum not attained |
| 6 (127 sites) | 164525845/2383, attained at root 3575 | 19121711/277, attained at root 2077 |

The depth-six minus extrema before reduction are 95608555 and 1385. The depth-six limiting ratio on both rails is 16777216/243. Thus the all-equal limiting result is distinct from finite optimization: both signs attain smaller values at depth six. These are inverse trees, not cycles.

## Separate limiting geometry and finite offsets

Use the [limiting collar dynamic program](https://github.com/eliottcassidy2000/math/blob/0da2be212d71d882917058e518c88957c51e78e8/research/weil-collatz-eligible-binary-tree-optimal-limiting-collars-depth-six.md) and [depth-four finite method](https://github.com/eliottcassidy2000/math/blob/185fee2f9770a24a7938207938882545f21c4322/research/weil-collatz-depth-four-finite-signed-collar.md). For depth D the normalized signed correction is at most (3/2)^D−1. With root z, an ordinary collar is at least its slope ratio times [1−((3/2)^D−1)/z]. The next possible higher slope ratios on the 2^a3^b grid (|b|<=D) are 6912 at depth five and 73728 at depth six. They cannot beat the respective limits for z>=104 and z>=164. An exhaustive small-root test excludes all candidates at or below the limiting ratio for roots below those cutoffs; it deliberately does not require distinctness for exclusion.

At the limiting ratio the extreme slope depths differ by D−1, so the least slope is either 1 (the root) or 2/3 (the unique first-level child with exponent one). It is enough to inspect those two slope rectangles. The least slope must occur, otherwise the feasible stencil would beat the already sharp limiting result. At each rectangle and root residue, keep the smallest possible signed affine offset at the top slope. As before recurse by taking the second-smallest viable child cost with different exponents. Vertices below the top slope contribute no cost to this particular recursion. That makes the calculated quotient an exact lower bound even if a lower-slope interior vertex overtakes the top at some finite root. There is no analogous uncertainty at the lower slope in the formula: choosing that site gives the denominator of this lower bound, regardless of whether some other site is smaller. In each residue class the quotient is fractional linear. If it lies below the limiting ratio it is smallest at the first positive odd representative. Reconstruct the chosen tree there and verify that its actual extrema realize the bound and all sites are distinct and eligible. If no class admits a nonpositive correction the limiting infimum is unattained.

[Residue reflection](https://github.com/eliottcassidy2000/abstract-structures/blob/e8785705eb31668f0acfb5b5fb56b0c7cbeefb10/concepts/same-address-descent/signed-finite-tree-collar-compiler.md) preserves admissible shapes but switches affine signs. The [signed path interval theorem](https://github.com/eliottcassidy2000/math/blob/4bcb379630a49b4bfc70f0743d057abb68c64548/research/hardy-collatz-critical-interval-collar-signed-largest-gap.md) has a single critical-sign rule; a tree instead allows alternate top leaves. The [height envelope](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md) gives a separate finite-height exclusion rather than assuming the limiting shape decides attainment.

## Exact replay

```js
function finite(D,A,B){
 const p=Array.from({length:D+2},(_,i)=>3**i), cap=p[D+1];
 let RA=Infinity,RB=1;
 for(let b=-D;b<=D;b++)for(let a=-50;a<=50;a++){
  let x=2**Math.max(a,0)*3**Math.max(b,0),y=2**Math.max(-a,0)*3**Math.max(-b,0);
  if(BigInt(x)*BigInt(B)>BigInt(A)*BigInt(y)&&(!Number.isFinite(RA)||BigInt(x)*BigInt(RB)<BigInt(RA)*BigInt(y))){RA=x;RB=y;}
 }
 const Z=Math.floor(RA*B*(3**D-2**D)/(2**D*(RA*B-A*RB)))+1;
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const result=[];
 for(let S of [1,-1]){
  let best=[A,B], winner=null, rootReport=[];
  function small(v,m,d){if(v<m||B*v>A*m||v%3===0)return false;if(d===D)return true;let kids=0;for(let u=2;B*(u*v-S)<=3*A*m;u*=2){const t=u*v-S;if(t%3===0&&small(t/3,m,d+1)&&++kids===2)return true;}return false;}
  let few=[];for(let z=1;z<Z;z+=2)for(let m=1;m<=z;m+=2)if(small(z,m,0))few.push([z,m]);
  for(let L of [2*p[D-1],p[D]]){
   if(L*A%B)continue;
   const U=L*A/B,lc=L===p[D]?0:p[D-1];
   for(let v=1;v<cap;v++){
    function dp(d,H,C,w){
      const E=2**H*p[D-d],off=S*C*p[D-d];if(E<L||E>U||w%3===0)return [Infinity,null];
      const own=E===U?-off:-Infinity;
      if(d===D)return [own,[]];
      let kids=[];
      for(let j=1;2**(H+j)*p[D-d-1]<=U;j++){
       const zz=(2**j*w-S)%p[D+1-d];
       if(zz%3)continue;
       let [x,T]=dp(d+1,H+j,2**j*C+p[d],((zz+p[D+1-d])%p[D+1-d])/3);
       if(x!==Infinity)kids.push([x,j,T]);
      }
      if(kids.length<2)return [Infinity,null];
      kids.sort((a,b)=>a[0]-b[0]);
      return [Math.max(own,kids[1][0]),kids.slice(0,2).map(([,j,T])=>[j,T])];
    }
    let [off,T]=dp(0,0,0,v);
    if(!Number.isFinite(off))continue;
    const z=v%2?v:v+cap;
    const n=U*z+off, m=L*z-S*lc;
    rootReport.push([v,L,off,off*L+U*S*lc]);
    if(BigInt(n)*BigInt(best[1])<BigInt(best[0])*BigInt(m)){
     const V=[];function walk(z,T){V.push(z);for(const [j,U] of T)walk((2**j*z-S)/3,U)}walk(z,T);
     best=[n,m];winner={z,T,low:Math.min(...V),hi:Math.max(...V),w:V.length,distinct:new Set(V).size,eligible:V.every(x=>x>0&&x%2===1&&x%3!==0)};
    }
   }
  }
  const g=gcd(...best); result.push({S,best:best.map(x=>x/g),winner,few,rootReport});
 }
 return {D,RA,RB,Z,result};
}
const A=finite(5,524288,81),B=finite(6,16777216,243);
if(A.RA!==6912||B.RA!==73728||A.Z!==104||B.Z!==164)throw Error("slope gap");
if(A.result.some(x=>x.few.length||x.winner||x.rootReport.some(u=>u[3]<=0)))throw Error("depth five");
const [u,v]=B.result;
if(String(u.best)!=="164525845,2383"||String(v.best)!=="19121711,277"||u.winner.z!==3575||v.winner.z!==2077)throw Error("depth six");
for(const x of B.result){
 const w=x.winner;if(x.few.length||!w.eligible||w.distinct!==127||BigInt(w.hi)*BigInt(x.best[1])!==BigInt(w.low)*BigInt(x.best[0]))throw Error("witness");
}
```
