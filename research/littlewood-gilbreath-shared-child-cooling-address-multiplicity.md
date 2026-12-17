# One exact child and one hot apex can forget every first-cooling address

The [depth-four two-history seam](https://github.com/eliottcassidy2000/math/blob/26231d137191bf37d82cfbf2fb7869bc379d421f/research/gilbreath-shared-child-first-crossing-hot-dyadic-seam.md) retains the entire right child and the exact first odd apex but loses the left history. There can be more than two histories. Here cooling means first height at most one, and inputs are positive half-gaps. Before the first odd apex cooling is therefore a visit to zero.

## Three histories on actual consecutive primes

Keep the right child exactly (4,2,10,5). The following three starts have different first-cooling labels but all five initial parities agree and every final apex is the first odd value, 3.

| Start prime | First half-gap | Left rail | First cooling |
|---:|---:|---|---|
| 123817 | 2 | 2,2,0,6,3 | depth 2 |
| 89237 | 12 | 12,8,6,0,3 | depth 3 |
| 3794003 | 18 | 18,14,12,6,3 | never before the seam |

The histories may meet before the apex; the requirement is a shared exact apex, not a first meeting there. The cap census treats a cold/cold/never triple sharing the same right child. For starts above 19, the necessary separate-wheel conditions first permit a triple at cap 14, uniquely: first half-gaps 2,6,14, right child (6,10,12,3). The smallest **common-wheel** triple needs cap 26, uniquely: first half-gaps 10,16,22 and right child (26,10,20,19). The actual table above has cap 18 and does not require the three actual starts to have common residues. All finite wheel tests here inspect odd primes through 19, enough because each union has at most 16 raw offsets. At cap 14 the unique triple is only asserted admissible, not realized.

## Exact address lower bound at arbitrary depth

Any list of positive drivers b_j, 0≤j<d, can be built as the left edge of one right child with bottom half-gaps
```
g_j = sum_{t=0}^j binomial(j,t) b_t.
```
Its finite differences are nonnegative by binomial inversion, so taking absolute values does not change them. For this fixed child the left rail from entrance x follows x_(j+1)=|x_j−b_j|. This isolates the arithmetic residual history on a fixed geometric chart, as in the [atlas's contact-cycle residual analogy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/filtered-cycle-residual-code-mondrian.md).

* Set b_j=2^(d−1−j)B, where B>1 is odd. For each i=1,…,d−1, enter at x_0=b_0+⋯+b_(i−1). The rail first reaches zero at i, and continued folding gives the first odd apex B: following zero, the rail stays at twice the current driver until the last fold (or starts that fold at zero). The entrance b_0+⋯+b_(d−2)+2B never cools and produces the same apex. This realizes **all d possible labels** given a positive even entrance, namely the d−1 addresses and never. The shared exact child and apex thus require an additional **ceil(log₂ d)** bits in the worst case to recover the label. Choose B divisible by all odd primes up to 1+d(d+1). The union of all marked prime offsets is then admissible: at small odd primes every offset is zero, at 2 all offsets are even, and at larger primes there are fewer offsets than residues.
* If the apex must stay **3**, take b_0=⋯=b_(d−2)=L and b_(d−1)=3, where L>6 is even and divisible by every odd prime up to 1+d(d+1). Entering at iL first cools at i; zero then alternates with L. Every address i congruent to d−1 mod 2 gives zero just before the last fold, hence apex 3. The never-cold entrance (d−1)L+6 also produces 3. This gives **floor(d/2)+1** labels. The undoubled offset union is contained in {0,3,6,9} modulo each small odd prime; it misses a class at 3 and at every p≥5. Large primes and 2 are handled as before.

Both families work in particular at all dyadic depths. The [pinned CRT/Dickson construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) can force their skipped sites composite in separate progressions while preserving a chosen common finite wheel phase. Consecutive-prime realizations of the arbitrary-depth families are conditional on Dickson. The depth-four table is unconditional. None concerns the actual boundary anchored at prime 2.

## Replay

```js
console.log((()=>{
const pp=[3,5,7,11,13,17,19], rail=g=>{let a=g.slice(),r=[];while(a.length){r.push(a[0]);a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));}return r;}, off=g=>{let a=0;return[0,...g.map(x=>a+=2*x)];}, adm=(w,P=pp)=>P.every(p=>new Set(w.map(x=>x%p)).size<p);
function replay(cap){
 const sub=[], uni=[];let four=0;
 for(let b=2;b<=cap;b+=2)for(let c=2;c<=cap;c+=2)for(let d=2;d<=cap;d+=2)for(let e=1;e<=cap;e+=2){
   const G=[];
   for(let a=2;a<=cap;a+=2){const w=[a,b,c,d,e],r=rail(w);if(r[4]!==3||!adm(off(w)))continue;G.push({w,r,h:r.findIndex(x=>x<=1)});}
   if(new Set(G.map(a=>a.h)).size>3)four++;
   for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++)for(let k=j+1;k<G.length;k++){
     const W=[G[i],G[j],G[k]];
     if(new Set(W.map(x=>x.h)).size!==3||!W.some(x=>x.h===-1))continue;
     sub.push(W);
     if(adm(W.flatMap(a=>off(a.w))))uni.push(W);
   }
 }
 return {count:sub.length, union:uni.length, four, example:uni[0]??sub[0]};
}
for(let h=4;h<14;h++)if(replay(h).count)throw h;
for(let h=4;h<26;h++)if(replay(h).union)throw h;
if(replay(14).count!==1||replay(26).union!==1)throw "cuts";
const P=[123817,89237,3794003],X=[2,12,18];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let k=0;k<3;k++){const A=off([X[k],4,2,10,5]);
 for(let j=0;j<=A.at(-1);j++)if(prime(P[k]+j)!==A.includes(j))throw [k,j];
}
function build(b){let d=b.length,z=[...b],g=[z[0]];for(let k=1;k<d;k++){for(let j=0;j<d-k;j++)z[j]+=z[j+1];g.push(z[0]);}return g;}
for(let d=2;d<=24;d++){
 const B=3,b=Array.from({length:d},(_,j)=>B*2**(d-1-j)),g=build(b);
 let x=0;
 for(let i=1;i<d;i++){x+=b[i-1];const a=rail([x,...g]);if(a.findIndex(y=>y<=1)!==i||a.at(-1)!==B)throw [d,i,a];}
 const hot=rail([x+2*B,...g]);if(hot.some(y=>y<=1)||hot.at(-1)!==B)throw hot;
 const R=build([...Array(d-1).fill(210),3]);
 for(let i=1;i<d;i++)if((i-d+1)%2===0){const a=rail([210*i,...R]);if(a.findIndex(y=>y<=1)!==i||a.at(-1)!==3)throw a;}
 const z=rail([210*(d-1)+6,...R]);if(z.some(y=>y<=1)||z.at(-1)!==3)throw z;
}
return [replay(14),replay(26)];
})());
```
