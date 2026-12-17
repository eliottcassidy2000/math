# Encode only the Witt shift lattice in a bare tournament

**Scope.** The [adjacent-moment theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0d1b9c1e6c0ae4aa27f2b47a809fafc634a1314d/sources/project11-directional-shift-stabilizer-hankel-smith.md) says that the fixed-product polynomial shift condition is a two-column row test H. A [reversible bare tournament wrapper](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9867089cb233390a6bd0bac91e0fc0552dcce1d2/sources/project11-bare-tournament-reversible-label-wrapper.md) can reconstruct an entire companion matrix, but the shift test does not need that payload.

**Result.** Preserve the full named shift stabilizer at every prime/depth, or its allowable scalar and frame choices, by encoding only the row lattice L≤Z² of H. For rank two and I=[Z²:L], a bare tournament with O(√log(2+I)) vertices suffices. This order is worst-case sharp in a uniform encoder on fixed-product shift tests of index at most I, already for split quadratics. This is incidence decoding, not recovery by ordinary traces or the spectrum.

## What is retained

Replace H by any exact integer basis of its row lattice, e.g. row Hermite normal form in the original two named coordinates. For a scalar c and a column shift x, this preserves all tests cHx=0 in every Z/m, by integer linear combination in both directions. It therefore keeps both Smith factors and the named direction; the two Smith factors alone would not keep the direction. It also keeps the feasible set of column directions in a bounded-height frame problem, because those are feasibility tests on exactly the same rows. No shift test is lost; the polynomial itself, separate root positions, and named witness evaluation need not be recovered.

In rank two write the basis as (a,b),(0,c) with a,c>0 and 0≤b<c. Then ac=I and all entries are at most I. Here a is the gcd of first coordinates, and the y-coordinate b₀ of a single integral combination with first coordinate a is found by Bézout. Subtracting u/a times (a,b₀) from each input row (u,v) leaves vertical coordinates generating cZ. Reduce b₀ modulo c. Rank one uses the true signed generator, not the primitive generator of its saturation; the latter can drop a real p-adic cost. Rank zero has empty basis. These cases can be encoded by a fixed rank header and the same bit packing below, with a bound in terms of the largest absolute entry for rank one.

## Where the square root comes from

Serialize the rank and the at most three entries using prefix codes for nonnegative integers (zigzag for signed entries). A full-rank lattice takes O(log(2+I)) bits. Choose the smallest even m≥4 with m(m−1)/2 large enough, put these bits on the upper-triangular arc choices of an ordered m-vertex tournament, and pad the unused suffix with zero. Apply the published reversible wrapper to this arbitrary core. Its 2m+ceil(log₂ m)+2 total vertices are O(√log(2+I)). One could also use the [sparser address wrapper](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9862a971bdd178bd52ce349a2bffb5598e48cc0f/sources/project11-bare-tournament-sparse-address-scaffold.md); it improves overhead, not the order. Full incidence recovers the ordered upper triangle, the prefix code recovers the canonical basis, and the same basis works for all p. The payload arcs themselves store independent bits; a long Horner route is unnecessary for this observer.

For the lower bound take G=U(U−hV), h=1,…,⌊√I⌋. The derivative coefficient rows (2,−h),(−h,0) have index h², so these are distinct lattices of index ≤I. Distinct finite-index lattices cannot give identical all-modulus kernels: reduce modulo a common multiple of the indices; the annihilator in the perfect pairing of (Z/m)² determines the lattice image and hence L. Restricting shifts at p to p times a column does not weaken this argument when every precision is queried. A uniform bare-tournament encoding must therefore distinguish at least ⌊√I⌋ outcomes. At most Σ_(j=1)^n 2^(j(j−1)/2) labelled tournaments, hence at most that many isomorphism classes, have order ≤n. The worst-case lower bound is Ω(√log I), matching the construction. This lower bound applies to the full named, all-modulus shift observable, not necessarily to any single scalar toll.

## Small exact checks

```js
function eg(a,b){
 if(b===0n) return [a<0n?-a:a,a<0n?-1n:1n,0n];
 const [g,s,t]=eg(b,a%b);return [g,t,s-a/b*t];
}
const gcd=(a,b)=>eg(a,b)[0];
function hnf(rows){
 let a=0n,b=0n;
 for(const [u,v] of rows){const [g,s,t]=eg(a,u);a=g;b=s*b+t*v;}
 if(a===0n){const c=rows.reduce((z,[,v])=>gcd(z,v),0n);return c?[[0n,c]]:[];}
 const c=rows.reduce((z,[u,v])=>gcd(z,v-(u/a)*b),0n);
 return c?[[a,(b%c+c)%c],[0n,c]]:[[a,b]];
}
const sig=x=>x>=0n?2n*x:-2n*x-1n;
const des=x=>x%2n?-(x+1n)/2n:x/2n;
const gamma=x=>{const s=(x+1n).toString(2);return "0".repeat(s.length-1)+s;};
function pack(rows){
 const bits=rows.length.toString(2).padStart(2,"0")+rows.flat().map(x=>gamma(sig(x))).join("");
 let m=4;while(m*(m-1)/2<bits.length)m+=2;
 const A=Array.from({length:m},()=>Array(m).fill(0));
 let k=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  A[i][j]=+(bits[k++]==="1");A[j][i]=1-A[i][j];
 }
 return A;
}
function unpack(A){
 let s="";for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++)s+=A[i][j];
 const n=parseInt(s.slice(0,2),2);let k=2;
 const read=()=>{const j=s.indexOf("1",k),len=j-k+1;k=j+len;return des(BigInt("0b"+s.slice(j,k))-1n);};
 return Array.from({length:n},()=>[read(),read()]);
}
const repr=x=>x.map(r=>r.join(",")).join(";");
const legal=(rows,m,a,b)=>rows.every(([u,v])=>(u*a+v*b)%m===0n);
const banks=[[],[[0n,-7n],[0n,21n]],[[4n,-6n],[10n,-15n]],[[6n,1n],[-3n,19n]]];
for(let h=1n;h<=20n;h++)banks.push([[2n,-h],[-h,0n]]);
for(const R of banks){
 const L=hnf(R), T=unpack(pack(L));
 if(repr(T)!==repr(L))throw Error("payload");
 for(let m=1n;m<=17n;m++)for(let a=0n;a<m;a++)for(let b=0n;b<m;b++)
  if(legal(R,m,a,b)!==legal(T,m,a,b))throw Error("shift kernel");
}
```
