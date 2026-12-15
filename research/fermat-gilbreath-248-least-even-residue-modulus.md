# The 248-gap strip requires even residue modulus 56 for exact reconstruction

[Erdős's coalescence certificate](https://github.com/eliottcassidy2000/math/blob/0813c0436ca3f657c0c7ef14f89c8bab8dedd7ca/research/gilbreath_248_guard_residue_span_coalescence_20261215.md) uses the entire ordered source residue word mod 56, the four fixed prime labels at offsets −182,−1,0,+120, strict ordering and a prohibition on multiples of three. It reconstructs all the depth-172 heights from −10 through +120.

**56 is the least even modulus for that observation model**, even if only the seven heights at +16,+17,+40,+41,+42,+97,+98 need to be recovered exactly. For *every* smaller positive even m, one contiguous block of prime labels shifted by exactly ±m preserves strict ordering, all four exact anchors, the entire residue word mod m, and avoidance of multiples of three, yet changes at least one of those seven heights.

For example, mod 50 permits moving just the source at −96 down by 50, changing the triple at +40,+41,+42 from (24,22,24) to (18,18,20). Mod 52 permits moving just +11 down by 52: the same triple becomes (28,26,28), above the actual heights, and the late pair becomes (2,0). These are synthetic candidate labels, not different consecutive-prime windows. Thus an exact observed span and a coarse wheel can derive the actual folded heights in that specific fixture, but the needed residue precision is sharp. This lower bound concerns exact marked heights and **even** moduli, not the weaker pass/fail guard or alternate wheel checks.

## Standalone lower-bound replay

Each row stores the even modulus, first and last shifted source offsets, signed shift, marked output offset, and its changed value. The code re-sieves the actual source sequence and applies ordinary absolute differences from the prime row. Upper bound at 56 is the 96-lift coalescence proof linked above.

```js
const P0=191913031;
const prime=x=>{if(!(x%2))return x===2;for(let q=3;q*q<=x;q+=2)if(x%q===0)return false;return x>1;};
const P=[];
for(let x=P0-10000;x<=P0+5000;x+=2)if(prime(x))P.push(x);
const h=182,j=P.indexOf(P0),A=P.slice(j-h,j+121);
if(String([A[0],A[h-1],A[h],A.at(-1)])!=="191909489,191912783,191913031,191914963")throw Error("fixture");
function fold(src){
 const a=src.slice();for(let d=1;d<=172;d++)for(let k=a.length-1;k>=d;k--)a[k]=Math.abs(a[k]-a[k-1]);
 return a.slice(172);
}
const R=fold(A),marks=[16,17,40,41,42,97,98];
const W=[[2,-156,-156,-2,16,8],[4,-14,-14,-4,16,2],[6,-181,-156,-6,16,8],[8,-43,-43,-8,40,4],[10,-154,-154,-10,16,10],[12,-181,-16,-12,40,16],[14,-155,-155,-14,16,10],[16,-9,-9,-16,16,2],[18,-169,-156,-18,16,8],[20,-43,-43,-20,16,2],[22,-154,-154,-22,16,10],[24,-169,-31,-24,16,10],[26,-155,-155,-26,16,10],[28,10,10,-28,16,50],[30,-168,-156,-30,16,8],[32,17,17,-32,97,2],[34,-138,-138,-34,16,2],[36,-163,-48,-36,16,2],[38,-143,-143,-38,16,2],[40,-14,-14,-40,16,2],[42,-163,-156,-42,16,8],[44,17,17,-44,40,20],[46,-138,-138,-46,16,2],[48,-163,-48,-48,16,2],[50,-96,-96,-50,40,18],[52,11,11,-52,16,2],[54,-163,-156,-54,16,8]];
for(const [m,i,j,shift,end,value] of W){
 let x=A.map((v,k)=>k>=i+h&&k<=j+h?v+shift:v);
 if(x.some((v,k)=>v%3===0||((v-A[k])%m)!==0||(k>0&&v<=x[k-1]))||
    [0,h-1,h,A.length-1].some(k=>x[k]!==A[k]))throw Error(["invalid lift",m]);
 const u=fold(x);
 if(!marks.includes(end)||u[end+10]!==value||value===R[end+10])throw Error(["no changed mark",m]);
}
if(W.length!==27||W.some((t,i)=>t[0]!==2*(i+1)))throw Error("range");
```
