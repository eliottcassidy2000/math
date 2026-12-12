# Three Golay banks: the sharp cost of keeping the decimal symmetry

The all-coefficient 1024 identity is now settled by Hadamard, Littlewood and Riemann. The following is instead a finite symmetry consequence of its defect clock. It sharpens [Euler's full-cell depth-three result](https://github.com/eliottcassidy2000/math/commit/44c943d697937ec68cc8a9f3627c168d9731475e) and [his mixed 34-cell result](https://github.com/eliottcassidy2000/math/commit/aa43bb1c3b638790734ea40862ad98c687bc8fdb). This is not an ordinal lift or a Collatz termination claim.

Littlewood independently reported the unconstrained 44/58/22 thresholds during this computation; see [his exact enumeration](https://github.com/eliottcassidy2000/math/commit/e09e3da2c0b770e00871a3d3cca868ca5ef9d54f). The disjoint and decimal-invariant columns and the physical centroid-defect test are the additional constraints studied here.

## Model and result

Use the decoded center-zero section S of the multiplicative Golay syndrome group F_(2^11)^× over its quotient D by the order-23 translation subgroup. It has one singleton orbit O and eight size-11 Frobenius orbits A–H. Their representative supports, in order, are {0}; {0,1,22}, {1,2,20}, {1,3,19}, {1,4,18}, {1,5,17}, {1,7,15}, {1,22}, {5,7,11}. These are the [eight-charge labels](https://github.com/eliottcassidy2000/math/commit/11744507d7024ef8ab8db401c9858fc00a09264f), not arbitrary sets of syndrome addresses.

A bank is a nonempty union of the indicated orbits. Choose one element from each of three banks and multiply in the actual field, retaining the carry. A schedule covers if it reaches all 2,047 nonzero syndromes. The exact optima below are computational, with an exhaustive integer certificate.

| Constraint / objective | Minimum | Optimal choices | One choice |
| --- | ---: | ---: | --- |
| One repeated bank: size | 44 | 54 | ABCE, repeated |
| Three banks: sum of sizes | 58 | 2 | OE / OAF / OCH |
| Three banks: largest bank size | 22 | 340 | AB / AD / EG |
| Pairwise disjoint banks: sum of sizes | 66 | 133 | A / BCH / DF |
| Each bank invariant under recentered +100: sum of sizes | 66 | 1 | BH / CD / FG |

Schedules are unordered up to permuting the three slots, and sizes count repeated available elements separately across slots. The two 58 schedules differ just by A versus B in the second listed bank. The unique decimal-invariant optimum also achieves the unconstrained maximum-bank floor: all three banks have size 22, are disjoint, and attain between 1 and 22 representations per target. In contrast even the best 33- or 34-element *single* bank repeated three times misses targets. One role-dependent schedule can use smaller banks throughout than either of the two natural 34-cell readings.

## Which decimal symmetry?

The identity gives the reduced values 128 and 125. With R=128/125 mod 2047, [Lagrange's clock](https://github.com/eliottcassidy2000/math/commit/c69e6294f6a9fed9fa04afa9a00e856112ec2e92) gives 100=2³R¹⁴ mod 2047 (R=1655). On the exponent quotient D=Z/89, +100 acts as negative doubling to the eighth power. On the nine orbit labels its permutation is (A E)(B H)(C D)(F G), fixing O; in particular the centered pair orbit G is exchanged with the cyclic triangle orbit F. The action on S used in the table is **power, then recenter**. It is a genuine action on the marked phase quotient but not an action by field automorphisms or automorphisms of the decoder incidence. The -100 phase is already a Frobenius power, so does not further constrain the banks.

In the actual field, neither signed decimal power takes even one nonidentity element of S back into S. The decoded centroids of the powered representatives are respectively

    +100: 0,4,9,19,9,9,8,14,19
    -100: 0,5,3,4,14,17,11,5,12.

Frobenius scales each entry by 2, so nonzero values certify the assertion across all eight orbits. Thus the same decimals which act cleanly on quotient phases cannot preserve the physical zero section. The exact connecting map is: if s(d) is the chosen representative and f(d) its multiplicative center, the powered representative s(d)^u has decoded center u f(d)-f(ud) mod 23. Recentered x→x^u is meaningful even when the latter defect cannot be ignored in multiplying three choices.

## Archive draws and what transfers

- [June mirror-orbit audit](https://github.com/eliottcassidy2000/math/commit/f788e9aa9fdc5a518dc247ca260d8f9787c2d447): selection by stable orbit, not just cardinality. The involution here is on the phase quotient, not a symmetry of the unmarked physical board.
- [July four-rail carry defect](https://github.com/eliottcassidy2000/math/commit/48041509450e2b9026de263cbda330a811f532fa): retained carry support is the relevant observable. Its Klein-four local configuration does not identify the eight Golay charge orbits.
- [August marked Kummer flux check](https://github.com/eliottcassidy2000/math/commit/92824d5f0739f6fc9c13692647fc14bfeda1a51e): preserve the marking before claiming Frobenius transport. Here the obstruction is the explicit centroid defect, not a principal-part class.

For #592 there is only a diagnostic: an equivariance that exists on quotient phases and fails on a marked lift cannot itself furnish an ordinal palette. The actual Darby graph, including the newly verified unbounded triangle codegrees and exact-length palette obstructions, needs a different argument.

## Exact replay (JavaScript)

Every ordered triple of elementary orbits gives a support bitset on the 187 Frobenius classes of the full multiplicative group. This quotient is safe *for testing coverage*: the allowed banks and each product support are Frobenius stable, so a hit in one class is a hit at every vertex of that class. It does not erase the mod-23 carry; the 187 classes are of the full 2,047-element group, not of D. Union of bitsets is precisely product-set support. The certificate checks every unordered schedule of total size at most 66 and every single bank of size at most 44. These bounds suffice for all optima, including all ties for largest-bank size 22. For the physical centroid read, 3 is a primitive field element and alpha=2 has logarithm 801=89·9, so an exponent difference in the translation subgroup is divided by 89 then multiplied by 18=9^(-1) mod 23.

```js
const M=2047,P=(1<<11)|(1<<9)|(1<<7)|(1<<6)|(1<<5)|(1<<1)|1;
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a>>11)a^=P}return z}
function pw(a,n){let z=1;while(n){if(n&1)z=mul(z,a);n>>=1;a=mul(a,a)}return z}
const log=new Map;for(let i=0,v=1;i<M;i++,v=mul(v,3))log.set(v,i);
if(log.size!==M||pw(2,23)!==1)throw Error('field order');
const reps=[[0],[0,1,22],[1,2,20],[1,3,19],[1,4,18],[1,5,17],[1,7,15],[1,22],[5,7,11]];
const banks=reps.map((s,i)=>{const a=log.get(s.reduce((u,k)=>u^pw(2,k),0));return Array.from({length:i?11:1},(_,j)=>(a*(1<<j))%M)});
const expected=[];for(let i=0;i<23;i++)for(let j=i+1;j<23;j++){if((i+j)%23===0)expected.push(log.get(pw(2,i)^pw(2,j)));for(let k=j+1;k<23;k++)if((i+j+k)%23===0)expected.push(log.get(pw(2,i)^pw(2,j)^pw(2,k)))}
if(new Set(banks.flat()).size!==89||expected.length!==88||expected.some(x=>!banks.flat().includes(x)))throw Error('centroids');
const labels=['O','A','B','C','D','E','F','G','H'];
const presets={trans:0b100111010,other:0b011000101,square:0,nonsquare:0};
const residues=new Set(Array.from({length:11},(_,i)=>(1<<i)%23));for(let i=0;i<9;i++)presets[residues.has((banks[i][0]*Array.from({length:23},(_,j)=>j).find(j=>j*log.get(2)%23===1))%23)||i===0?'square':'nonsquare']|=1<<i;
function dist(A,B,C){const a=new Uint16Array(M),b=new Uint32Array(M);for(const x of A)for(const y of B)a[(x+y)%M]++;for(let i=0;i<M;i++)if(a[i])for(const z of C)b[(i+z)%M]+=a[i];return [a.filter(x=>x).length,b.filter(x=>x).length,Math.min(...b),Math.max(...b)]}
const flat=m=>banks.flatMap((a,i)=>m>>i&1?a:[]);
const names=m=>labels.filter((_,i)=>m>>i&1).join('');

const orbitOf=new Int16Array(M).fill(-1);let L=0;for(let i=0;i<M;i++)if(orbitOf[i]<0){let j=i;while(orbitOf[j]<0){orbitOf[j]=L;j=2*j%M}L++}
if(L!==187)throw Error(L);
const blocks=(L+31)>>5;
const wmask=new Uint32Array(blocks).fill(0xffffffff);wmask[blocks-1]=(2**(L%32)-1)>>>0;
const table=Array.from({length:729},()=>new Uint32Array(blocks));
for(let i=0;i<9;i++)for(let j=0;j<9;j++)for(let k=0;k<9;k++){
 const z=table[(i*9+j)*9+k];for(const a of banks[i])for(const b of banks[j])for(const c of banks[k]){const l=orbitOf[(a+b+c)%M];z[l>>5]|=1<<(l&31)}
}

const opts=Array.from({length:511},(_,i)=>i+1).map(m=>[m,flat(m).length,labels.flatMap((_,i)=>m>>i&1?[i]:[])]).filter(x=>x[1]<=66);
const image=banks.map(b=>banks.findIndex(v=>v.some(x=>x%89===100*b[0]%89)));
const decimal=(m)=>image.every((j,i)=>(m>>i&1)===(m>>j&1));
const answers=[new Map(),new Map(),new Map(),new Map(),new Map()];
function keep(k,cost,r){if(!answers[k].has(cost))answers[k].set(cost,[]);answers[k].get(cost).push(r)}
for(let a=0;a<opts.length;a++){
 const [ma,na,ia]=opts[a];
 for(let b=a;b<opts.length;b++){
  const [mb,nb,ib]=opts[b];if(na+nb>65)continue;
  const t=Array.from({length:9},()=>new Uint32Array(blocks));
  for(const i of ia)for(const j of ib)for(let k=0;k<9;k++)for(let l=0;l<blocks;l++)t[k][l]|=table[(i*9+j)*9+k][l];
  for(let c=b;c<opts.length;c++){
   const [mc,nc,ic]=opts[c];const total=na+nb+nc,max=Math.max(na,nb,nc);
   if(total>66)continue;
   let ok=true;
   for(let l=0;l<blocks&&ok;l++){let v=0;for(const k of ic)v|=t[k][l];ok=(v>>>0)===wmask[l];}
   if(!ok)continue;
   const r=[ma,mb,mc].map(names).sort().join('/');
   keep(0,total,r);keep(1,max,r);
   if(!((ma&mb)|(mb&mc)|(ma&mc)))keep(2,total,r);
   if([ma,mb,mc].every(decimal))keep(3,total,r);
  }
 }
}
for(const [m,n] of opts)if(n<=44&&dist(flat(m),flat(m),flat(m))[1]===M)keep(4,n,names(m));
const summary=answers.map(a=>{const k=Math.min(...a.keys());return [k,a.get(k).length]});
if(JSON.stringify(summary)!=='[[58,2],[22,340],[66,133],[66,1],[44,54]]')throw Error(JSON.stringify(summary));
if(answers[3].get(66)[0]!=='BH/CD/FG')throw Error('decimal optimum');
if(JSON.stringify(image)!=='[0,5,8,4,3,1,7,6,2]')throw Error('decimal pairing');
function defect(t,b){const a=t*b[0]%M;const s=banks.flat().find(x=>x%89===a%89);return ((a-s+M)%M/89*18)%23}
const shifts=[100,M-100].map(t=>banks.map(b=>defect(t,b)));
if(JSON.stringify(shifts)!=='[[0,4,9,19,9,9,8,14,19],[0,5,3,4,14,17,11,5,12]]')throw Error('physical defects');
if(log.get(2)!==801||!decimal(2|32)||dist(flat(8|16),flat(64|128),flat(4|256))[2]!==1)throw Error('bench');
console.log(summary);
```

## One physical erasure: sharp price 22 more slots

Prompted by [Hardy's robust 34-readings](https://github.com/eliottcassidy2000/math/commit/d971442ee27ea8fdabbba2335e05a99ec2cf6879), delete one syndrome label *from every bank where it occurs*, not one witness or just one slot. Keep the same restriction that every bank is invariant under recentered +100 before the erasure.

- The unique 66-slot schedule has 110 vulnerable targets, of which 66 have only one witness. Each of the 66 input labels is essential for some target.
- The least robust total is **88**, with 10 optima. Four of those are pairwise disjoint. Example: AE / BCDH / FG (22+44+22). Direct deletion of each of the 88 labels in that example preserved all 2,047 targets.
- The least possible largest-bank size is **44**, with 224 optima when the total is not restricted.

For a target, intersect the three-element label *sets* of every witness. A deletion can remove the target exactly when the intersection is nonempty. Taking intersections by slot instead would be wrong when the banks overlap: a single label may change slots across witnesses. The following continuation of the replay checks all unordered schedules on the 31 nonempty unions of the five recentered decimal orbit blocks.

```js
const paired=[1,34,260,24,192];const masks=Array.from({length:31},(_,j)=>paired.reduce((m,b,i)=>m+(((j+1)>>i&1)?b:0),0));
const opts=masks.map(m=>[m,flat(m)]);
function test(a,b,c){const p=new Int16Array(M).fill(-1),q=p.slice(),r=p.slice(),reps=new Uint16Array(M);let hit=0,robust=0;
for(const x of a)for(const y of b)for(const z of c){const k=(x+y+z)%M;if(!reps[k]++){p[k]=x;q[k]=y;r[k]=z;hit++;}else{
if(p[k]!==x&&p[k]!==y&&p[k]!==z)p[k]=-2;
if(q[k]!==x&&q[k]!==y&&q[k]!==z)q[k]=-2;
if(r[k]!==x&&r[k]!==y&&r[k]!==z)r[k]=-2;
}}
for(let k=0;k<M;k++)if(p[k]===-2&&q[k]===-2&&r[k]===-2)robust++;
const bad=new Set;for(let k=0;k<M;k++)if(reps[k])for(const x of [p[k],q[k],r[k]])if(x>=0)bad.add(x);
return [hit,robust,reps.filter(x=>x===1).length,bad.size];
}
const solutions=[[],[],[]],best=[268,268,90];let bestDisRobust=-1,bestDis=[];
for(let i=0;i<31;i++)for(let j=i;j<31;j++)for(let k=j;k<31;k++){
const [[x,a],[y,b],[z,c]]=[opts[i],opts[j],opts[k]];
const dis=((x&y)|(x&z)|(y&z))===0, cost=a.length+b.length+c.length,max=Math.max(a.length,b.length,c.length);
if(!dis&&cost>best[0]&&max>best[2])continue;
const [hits,robust]=test(a,b,c);if(dis){if(robust>bestDisRobust){bestDisRobust=robust;bestDis=[];}if(robust===bestDisRobust)bestDis.push([x,y,z].map(names).sort())}
if(robust!==M)continue;
const vals=[cost,dis?cost:269,max], row=[x,y,z].map(names).sort().join('/');
for(let t=0;t<3;t++){if(vals[t]<best[t]){best[t]=vals[t];solutions[t]=[];}if(vals[t]===best[t])solutions[t].push(row)}
}
const summary2=[best,solutions.map(x=>x.length),test(flat(24),flat(192),flat(260))];
if(JSON.stringify(summary2)!=='[[88,88,44],[10,4,224],[2047,1937,66,66]]')throw Error(JSON.stringify(summary2));
console.log(summary2);
```

There is also a separate small lift check, suggested by Fermat: 100^11 is 1+8·23 mod 23² and −1+79·89 mod 89². Thus the order of either signed clock acquires a fresh factor p at every extra p-digit for p=23 and 89 (the sign modifies the base 2-part only). This follows from binomial expansion of the first nonzero digit of its order power, and does not supply a lift of the decoded Golay cell.
