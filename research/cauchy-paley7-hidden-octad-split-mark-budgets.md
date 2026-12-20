# Marks that recover the eighth Paley label, and marks that recover the octad

A Paley(7) face coordinate is an unordered split of the labelled octad into two blocks of size four. We know a hidden alignment lies in S8. A **mark** asks for the image of one preselected split, with its two blocks still unordered. This is a split-image report, **not** a binary face-incidence read on a torus word. A bank uses distinct splits. We separate recovering the image of the added label ∞ from recovering the entire alignment.

| Allowed alignments and marks | Recover ∞: clean / one erasure / one wrong | Recover full alignment: clean / one erasure / one wrong |
|---|---:|---:|
| S8, all 35 splits | 3 / 5 / 6 | 5 / 6 / 8 |
| Known torus alignment, all 35 splits | 2 / 3 / 5 | 3 / 4 / 5 |
| Known torus alignment, only its 14 face splits (j=0) | 3 / 4 / 6 | 3 / 4 / 6 |
| Known torus alignment, only its 21 nonface splits (j=1728) | 2 / 3 / 5 | 3 / 4 / 5 |

Here “known torus alignment” means both the original and image torus words are known, so one can compose with any alignment between them and work in the stabilizer PGL2(F7). The values j=0 and j=1728 distinguish the two menus by their [elliptic branch type](https://github.com/eliottcassidy2000/math/blob/f0c9f7376277260c005ae3917eb062c5eea3ff41/research/weil-paley7-torus-projective-octad-elliptic-branch-type.md). The sparser nonface menu offers better reports for the marked label than the face menu. None of the reports chooses the global converse of the tournament, since all split words are unsigned.

## Why the stabilizer is the right test

The [full S8 face-coordinate action](https://github.com/eliottcassidy2000/math/blob/430c966540b81be0f4ff111f82aff4b2fb394e62/research/euclid-paley7-face-code-point-plane-geometry.md#the-eighth-label-realizes-the-full-group-on-the-35-face-coordinates) sends two alignments to the same report precisely when their quotient fixes every queried split. For the marked-label goal the quotient is allowed to be nontrivial as long as it fixes ∞. If every pair with different answers differs in at least d reports, the bank survives d−1 announced erasures. One wrong report is correctable exactly when d≥3. Thus the columns are the tests obtained by requiring success after deleting zero, one, or two designated reports. The condition is necessary as well as sufficient under adversarial substitutions of split images.

In S8, give each label a binary signature across the queried splits by arbitrarily orienting their blocks. A permutation fixes the splits individually if and only if it induces a common binary translation on these signatures, preserving the multiplicity of every signature, followed by arbitrary permutations of labels with the same signature. Thus full recovery requires eight distinct signatures and no nonzero translation; recovering ∞ only requires its own signature to be unique, and no nonzero translation. With two splits, the signature counts are forced to be (a,4−a,4−a,a), so translation 11 always moves ∞. For the stronger four-split obstruction, all 222 balanced eight-element subsets of the four-dimensional binary cube have a nontrivial translation: 200 have translation group of size 2 and 22 have size 8. This is also certified by the bank census, without testing 40,320 permutations per bank. There are **210** clean three-mark banks for ∞ and **201,600** clean five-mark banks for full alignment. There are **19,187** five-mark banks protecting ∞ against an announced erasure and **152,040** six-mark banks protecting the full alignment against one. The no-seven-mark one-error obstruction for full alignment enumerates seven-mark banks using only their five-mark deletions.

In the known-word case, the clean two-mark banks recovering ∞ have a simple field description. Write a nonface split using its block containing ∞. The other three labels are an arithmetic progression in F7 with one uniquely determined midpoint. Two marks recover ∞ exactly when their two progressions have the **same midpoint and different unsigned strides**. The 21 successful pairs therefore form seven disjoint triangles on the 21 nonface splits. This immediately gives the seven three-mark, one-erasure banks: take all three strides at a single midpoint. For example, using 7 as ∞, the blocks 0127, 1457, and 1367 all have midpoint 1. The group census establishes the pair condition in both directions, and verifies the rest of the table.

The pre-registered split-image model is deliberately separate from [vertex erasures and binary face readings](https://github.com/eliottcassidy2000/abstract-structures/blob/da20341765b19b59bcf461158282f44ce7b19115/abstract-concepts/paley7-vertex-puncture-face-restoration-and-four-cycle-reads.md) and [oriented arc-metric reconstruction](https://github.com/eliottcassidy2000/math/blob/358007902fc2ea6dcff9d1a21302dd715917af7e/research/gauss-paley7-oriented-arc-metric-full-symmetry.md). The marked equal-midpoint slice also gives a concrete arithmetic meaning to the older [interval tournament’s displacement count](https://github.com/eliottcassidy2000/math/blob/fcfe141f76226fd11f774a3b4a24a98ace0f0b97/01-canon/theorems/THM-143-general-co-occ-linearity.md): the observable is not merely the split type, but the position of its midpoint within the chart.

## Replays: no optimization solver required

```js
const B=[];for(let m=128;m<256;m++){let n=0;for(let y=m;y;y&=y-1)n++;if(n===4)B.push(m);}
const memo=new Map();
function flags(ids){
 const id=ids.join();if(memo.has(id))return memo.get(id);
 const c=new Uint8Array(1<<ids.length),s=[];
 for(let x=0;x<8;x++){let v=0;for(let j=0;j<ids.length;j++)v|=((B[ids[j]]>>x)&1)<<j;s.push(v);c[v]++;}
 let good=true;for(let d=1;d<c.length;d++)if(c[s[7]^d]&&s.every(v=>c[v]===c[v^d])){good=false;break;}
 const bits=good?((c[s[7]]===1?1:0)|(new Set(s).size===8?2:0)):0;memo.set(id,bits);return bits;
}
const flag=(ids,goal)=>Boolean(flags(ids)&goal);
function passes(ids,goal,loss){
 if(!loss)return flag(ids,goal);
 if(loss===1)return ids.every((_,i)=>flag(ids.filter((_,a)=>a!==i),goal));
 for(let i=0;i<ids.length;i++)for(let j=i+1;j<ids.length;j++)if(!flag(ids.filter((_,a)=>a!==i&&a!==j),goal))return false;
 return true;
}
function scan(k,g,d,find=false){
 let hit=0;
 function f(xs,l){if(find&&hit)return;if(xs.length===k){if(passes(xs,g,d))hit++;return;}
  for(let i=l;i<=35-k+xs.length;i++)f([...xs,i],i+1);}
 f([],0);return hit;
}
const goodCounts=[[2,1,0,0],[3,1,0,210],[4,1,1,0],[4,2,0,0],[5,1,1,19187],[5,1,2,0],[5,2,0,201600],[6,2,1,152040],[7,2,2,0]];
for(const [k,g,d,n] of goodCounts)if(scan(k,g,d)!==n)throw Error([k,g,d,n]);
function fromNames(ss){return ss.split(' ').map(w=>B.indexOf([...w].reduce((v,k)=>v|(1<<Number(k)),0))).sort((a,b)=>a-b);}
for(const [ss,g,d] of [
 ['0127 0137 4567',1,0],['0127 0137 0237 1237 4567',1,1],
 ['0127 0137 0237 1247 3567 4567',1,2],
 ['0127 0137 0237 0147 1257',2,0],['0127 0137 0237 0147 1257 2457',2,1],
 ['0127 0137 0237 0147 1247 0257 1257 3457',2,2],
])if(!passes(fromNames(ss),g,d))throw Error(ss);

const inv=[0,1,4,5,2,3,6], mod=x=>(x%7+7)%7, GM=new Map();
for(let a=0;a<7;a++)for(let b=0;b<7;b++)for(let c=0;c<7;c++)for(let d=0;d<7;d++){
 if(!mod(a*d-b*c))continue;
 const p=Array.from({length:8},(_,x)=>{const den=x===7?c:mod(c*x+d);return den?mod((x===7?a:a*x+b)*inv[den]):7;});
 GM.set(p.join(''),p);
}
const G=[...GM.values()].filter(p=>p.join('')!=='01234567');if(G.length!==335)throw Error('PGL');
const cls=B.map(b=>{const t=[];for(let x=0;x<7;x++)if((b>>x)&1)t.push(x);const A=(x,y)=>[1,2,4].includes((y-x+7)%7);const face=A(t[0],t[1])===A(t[1],t[2])&&A(t[1],t[2])===A(t[2],t[0]);const center=t.find(x=>mod(t.reduce((v,y)=>v+y,0)-3*x)===0);if(!face&&center===undefined)throw Error(t);return{face,center};});
const fixed=G.map(p=>B.reduce((out,b,j)=>{let q=0;for(let i=0;i<8;i++)if((b>>i)&1)q|=1<<p[i];return q===b||q===(255^b)?out|(1n<<BigInt(j)):out;},0n));
const flagsP=[fixed.filter((_,i)=>G[i][7]!==7),fixed];
const bit=Array.from({length:35},(_,i)=>1n<<BigInt(i));
for(let i=0;i<35;i++)for(let j=i+1;j<35;j++){
 const q=bit[i]|bit[j],good=!flagsP[0].some(p=>(p&q)===q);
 if(good!==(!cls[i].face&&!cls[j].face&&cls[i].center===cls[j].center))throw Error([i,j]);
}
const expected=[
 [[[2,21],[3,7],[5,10178]],[[3,4032],[4,10570],[5,9296]]],
 [[[3,56],[4,14],[6,14]],[[3,56],[4,14],[6,14]]],
 [[[2,21],[3,7],[5,4074]],[[3,1120],[4,3024],[5,3528]]]
];
for(let q=0;q<3;q++)for(let goal=0;goal<2;goal++){
 const ix=B.map((_,i)=>i).filter(i=>q===0||cls[i].face===(q===1)), pool=[...new Set(flagsP[goal])],seen=new Map();
 function flag(ids){let m=0n;for(const i of ids)m|=bit[i];if(!seen.has(m))seen.set(m,!pool.some(x=>(x&m)===m));return seen.get(m);}
 function passes(ids,d){
  if(d===0)return flag(ids);
  if(d===1)return ids.every((_,a)=>flag(ids.filter((_,i)=>i!==a)));
  for(let a=0;a<ids.length;a++)for(let b=a+1;b<ids.length;b++)if(!flag(ids.filter((_,i)=>i!==a&&i!==b)))return false;
  return true;
 }
 for(let d=0;d<3;d++){
  const [k,want]=expected[q][goal][d];
  function scan(k){let n=0;function f(ids,j){if(ids.length===k){if(passes(ids,d))n++;return;}for(let l=j;l<=ix.length-k+ids.length;l++)f([...ids,ix[l]],l+1);}if(k>=d+1)f([],0);return n;}
  if(scan(k-1)!==0||scan(k)!==want)throw Error([q,goal,d]);
 }
}

const cube={};
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
for(let b=0;b<(1<<16);b++){
 if(pop(b)!==8||[0xAAAA,0xCCCC,0xF0F0,0xFF00].some(x=>pop(b&x)!==4))continue;
 let n=0;for(let d=0;d<16;d++){
  let y=0;for(let x=0;x<16;x++)if((b>>x)&1)y|=1<<(x^d);
  if(y===b)n++;
 }cube[n]=(cube[n]??0)+1;
}
if(JSON.stringify(cube)!=='{"2":200,"8":22}')throw Error('balanced 4-cube');

console.log('All minimum bank sizes and listed counts verified');
```
