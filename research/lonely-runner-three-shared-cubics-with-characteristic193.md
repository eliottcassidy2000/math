# One added cubic covers characteristic 193 and keeps the shared bank

[Hadamard's common menu](https://github.com/eliottcassidy2000/math/blob/fa9b172e43418c1726566d81caba239f29be6b4a/research/lonely-runner-common-two-cubic-menu-characteristic31-short-base.md) uses (1,3) and (4,12) at clock 64. It works in characteristic 31 and all odd characteristics with stable base at most 32. The new exact result is that **adding (1,14) suffices also at 193, at every primitive root**. The singleton is always read. At clock 64 this common three-cubic menu is optimal by the [no-two theorem at 193](https://github.com/eliottcassidy2000/math/blob/18deef86b9a8c81c175170257baea5033d45720b/research/lonely-runner-64-phase-no-fixed-two-cubic-bank.md). Scaling all three offset pairs by H gives the exact three-cubic optimum among strided banks at every dyadic clock 64H for this set of characteristics; [the strided transfer](https://github.com/eliottcassidy2000/math/blob/3a25cbbc2a696a04b67c67f4e2fd8eae85a392d1/research/lonely-runner-strided-fixed-bank-exact-transfer.md) applies since 193 has stable base 64. This does not settle the two arbitrary off-stride probes on wider clocks, other large stable bases, or any continuous Lonely Runner case.

There are exactly **22** third translate classes that extend Hadamard's particular pair this way, and exactly **7,863** unordered choices of two distinct added classes. The 22 singleton completions are:
```
[[1,14],[2,7],[2,9],[2,14],[2,16],[2,25],[3,25],[4,26],[5,11],[5,14],[5,18],[5,26],[6,22],[7,16],[7,17],[7,18],[7,21],[7,22],[7,23],[8,22],[9,18],[9,22]]
```

## Exhaustive compression

At root z=11 in F_193, the 32-bit half-mask x encodes signs (−1)^x_i. The half-polynomial vanishes iff the sum of z^i over set bits is (1/2)Σ z^i. Match the two disjoint 16-bit subset tables by complementary residue. Overall sign permits bit 0 to be fixed to zero: the matching finds exactly 11,126,784 words with that normalization. Physical translation permutes the vanishing conditions for *all* offset pairs at once. Modulo overall sign its orbits have 32 elements (a nontrivial stabilizing shift, raised to its even power that shifts by 32, would both preserve and negate the sign word). Keep the smallest packed word in each orbit, leaving exactly 347,712 rows.

For each row compute the 155 translated shape values. Testing all primitive roots is equivalent to testing all simultaneous odd-multiplier images of the physical bank at one root, since a relabeling of the half-word with antiperiodic carries is bijective. For purposes of vanishing there are 16 distinct multiplier actions on shapes modulo 32. The code compares **the two base probes in the same image**. Exactly 187 (row, multiplier) incidences remain that kill the base pair. Apply the inverse permutation to each bad row's vanishing probe set. A third offset succeeds iff it belongs to none of these 187 sets; a two-offset supplement succeeds iff its two classes are not jointly contained in any one. No independence of the bad marginals is used.

Concrete failure of the base pair: packed mask 260540384 and primitive root 154 in F_193 give values (0,0,0,36) for singleton, (1,3), (4,12), (1,14) respectively. Thus the last offset does repair that witness, but the proof needs the full shared census beyond it.

## Replay (Node.js)

```js
function run(){
const p=193,z=11,M=32,w=[1];for(let j=1;j<32;j++)w[j]=w[j-1]*z%p;
const target=w.reduce((a,b)=>a+b,0)*97%p,A=[];
for(let k=0;k<2;k++){let T=new Uint16Array(65536);for(let i=1;i<T.length;i++){let b=i&-i;T[i]=(T[i^b]+w[k*16+31-Math.clz32(b)])%p;}A.push(T);}
const [L,R]=A,lower=Array.from({length:p},()=>[]);for(let x=0;x<65536;x+=2)lower[L[x]].push(x);
const ev=m=>{const y=L[m&65535]+R[m>>>16];return y===target||y===target+193;};
function key(a,b){a&=31;b&=31;if(a>b)[a,b]=[b,a];return Math.min(a*32+b,(b-a)*32+(32-a),(32-b)*32+(32-b+a));}
const C=new Set();for(let a=1;a<32;a++)for(let b=a+1;b<32;b++)C.add(key(a,b));const keys=[...C].sort((a,b)=>a-b),P=keys.map(x=>[x>>>5,x&31]),n=P.length,id=(a,b)=>keys.indexOf(key(a,b)),ca=id(1,3),cb=id(4,12);
const maps=[], inv=[];
for(let u=1;u<32;u+=2){
 const T=P.map(([a,b])=>id(a*u,b*u)), I=new Uint8Array(n);
 T.forEach((k,j)=>I[k]=j);maps.push(T);inv.push(I);
}
const bad1=new Uint32Array(n),bad2=new Uint32Array(n*n),h=new Uint8Array(n),hits=[],rot=new Int32Array(32);
let words=0,orbits=0,baseFailures=0,first=0;
for(let y=0;y<65536;y++)for(const x of lower[(target-R[y]+p)%p]){
 const m=((y<<16)|x)>>>0;words++;
 let canonical=true;for(let a=1;a<32;a++){let u=(m>>>a)|(~m<<(32-a));u=(u^(u&1?-1:0))>>>0;if(u<m){canonical=false;break;}}
 if(!canonical)continue;orbits++;
 for(let a=1;a<32;a++)rot[a]=(m>>>a)|(~m<<(32-a));
 hits.length=0;h.fill(0);for(let j=0;j<n;j++){const [a,b]=P[j];if(ev(m^rot[a]^rot[b])){hits.push(j);h[j]=1;}}
 for(let k=0;k<maps.length;k++){
  const T=maps[k],I=inv[k];if(!h[T[ca]]||!h[T[cb]])continue;
  baseFailures++;if(!first)first=m;
  for(let l=0;l<hits.length;l++){
    const a=I[hits[l]];if(a===ca||a===cb)continue;
    bad1[a]++;
    for(let r=l+1;r<hits.length;r++){const b=I[hits[r]];if(b===ca||b===cb)continue;bad2[Math.min(a,b)*n+Math.max(a,b)]++;}
  }
 }
}
const single=[],double=[];for(let a=0;a<n;a++)if(a!==ca&&a!==cb){
 if(!bad1[a])single.push(P[a]);
 for(let b=a+1;b<n;b++)if(b!==ca&&b!==cb&&!bad2[a*n+b])double.push([P[a],P[b]]);
}
return {words,orbits,baseFailures,first,single,doubleCount:double.length,examples:double.slice(0,30)};
}
const a=run();
if(a.words!==11126784||a.orbits!==347712||a.baseFailures!==187||
   a.single.length!==22||a.single[0].join()!=="1,14"||a.doubleCount!==7863)
 throw Error(JSON.stringify(a));
console.log(a);
```

## Archive draws

- [Quintic Frobenius moment observers](https://github.com/eliottcassidy2000/math/blob/709bc16642a69d8d04cf8daeea9a60d3808b5344/research/quintic-frobenius-fixed-point-moment-budget-26-8-6-5.md): a small bank can depend decisively on which group action is being held fixed. Here the same unit image acts on both named probes; it is not legitimate to relabel each one separately.
- [Five-phase Collatz character banks](https://github.com/eliottcassidy2000/math/blob/fb3c325560531424b2475d6d9190d53ae8147f4d/research/collatz-29-five-phase-trace-sharp-low-shift-character-banks.md): distinguish separating a compressed trace from separating raw seeds. Here testing named-root zeros and testing an all-root menu are likewise different tasks even after normalizing the time phase.
- [Chan–Pak rotating seam cycle test](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md): local offsets must use one compatible global choice. The shared obstruction list here retains the *same* bad-row identity across extra probes, rather than intersecting two marginal histograms.
