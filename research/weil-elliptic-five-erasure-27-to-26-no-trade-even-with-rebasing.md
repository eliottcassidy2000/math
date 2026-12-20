# The cyclic five-erasure banks cannot trade down, even after rebasing

For the twelve [cyclic 27-lane five-erasure banks](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md), delete two lanes and insert one unused nonzero lane. No resulting 26-lane bank admits *any* basis of nine eligible names. In fact the maximum eligible rank is just **four**. Of 468 cyclic pair-orbit representatives, 462 have best possible rank three and six have best possible rank four. This strengthens the [fixed-name no-trade check](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md) without excluding unrelated asymmetric 26-lane designs.

## Complete named-selector check

A selector is any nonzero binary coefficient vector on the original nine generators; no original name is distinguished in the test. For each two-lane deletion and each prospective selector r, consider every other nonzero selector u. Compute the remaining weight of u outside r. If it is ≤4, no single insertion makes the distance six. If it is five, the inserted column x must satisfy r·x=0 and u·x=1. A projected weight ≥6 imposes no restriction. Any acceptable named row before insertion weighs at least six and at most nine: the row weight cannot decrease upon insertion; if it exceeds nine in the final bank the residual would have length at most 16 and cannot have binary dimension eight and distance six. A pre-insertion weight below six would leave fewer than seven total, which the [26-lane incidence bound](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md) excludes. The replay allows final weight six anyway, a harmless relaxation.

Fix x after checking these constraints and take the rank of all surviving r. An eligible full basis exists iff the rank is nine: restrictions on each r quantify over the whole code, not just a chosen basis. Under cyclic shifts the input bank is fixed as an unordered set, and all 511 row selectors and all insertion labels are permuted. Hence exactly one representative of each unordered deleted pair orbit suffices; the replay allows reusing a deleted lane as an insertion if it is no longer present, and thus includes shortening by one as a special test.

This is the same joint-selector method as the [four-erasure Piret trade](https://github.com/eliottcassidy2000/math/blob/25b866cb4d79d3077ca0d7ae834eede11db4844d/research/elliptic-four-erasures-24-second-piret-trade.md) and illustrates the atlas distinction between [named support, rank, and full gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). It does not use the [quadratic obstruction for a weight-nine pivot](https://github.com/eliottcassidy2000/math/blob/8e1689b7c4a030a7fa5d951f765485d2e1440f28/research/gauss-elliptic-five-erasure-quadratic-seam.md), which addresses unrestricted candidates. The overall five-erasure optimum is still 26 or 27.

```js

function replay(){
const wt=x=>x?1+wt(x&(x-1)):0, P=Array.from({length:512},(_,i)=>wt(i)&1);
const norm=x=>Math.min(...Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511));
const orb=x=>[...new Set(Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511))];
const O=Array.from({length:511},(_,i)=>i+1).filter(x=>norm(x)===x).map(orb);
const W=O.map(L=>Array.from({length:255},(_,i)=>L.reduce((s,x)=>s+(1-(x&1))*P[x&((i+1)<<1)],0)));
const bank=[];const S=Array(255).fill(0);
function gen(i,k,os){if(k===27){if(Math.min(...S)>=6)bank.push(os.flatMap(o=>O[o]));return}
for(let a=i;a<O.length;a++)if(k+O[a].length<=27){for(let z=0;z<255;z++)S[z]+=W[a][z];gen(a+1,k+O[a].length,[...os,a]);for(let z=0;z<255;z++)S[z]-=W[a][z];}}
gen(0,0,[]);
return bank;}
const banks=replay();
const r=(()=>{

const pc=new Uint8Array(2048);for(let x=1;x<pc.length;x++)pc[x]=1+pc[x&(x-1)];
const pop=x=>pc[x&2047]+pc[(x>>>11)&2047]+pc[x>>>22], p=pc.map(x=>x&1);
const rot=(x,k)=>((x<<k)|(x>>(9-k)))&511;
function rank(R){const B=Array(9).fill(0);let t=0;for(let x of R)while(x){let j=31-Math.clz32(x);if(B[j])x^=B[j];else{B[j]=x;t++;break}}return t;}
const hist={},records=[];let pairs=0, tested=0, viable=0, best=0,witness;
for(let b=0;b<banks.length;b++){
 const C=banks[b],W=Array.from({length:512},(_,i)=>C.reduce((s,c,j)=>s|(p[i&c]<<j),0));let h={};
 for(let i=0;i<C.length;i++)for(let j=i+1;j<C.length;j++){
  const a=C[i],d=C[j],key=Math.min(a,d)*512+Math.max(a,d);
  if(Array.from({length:8},(_,l)=>l+1).some(k=>{const x=rot(a,k),y=rot(d,k);return Math.min(x,y)*512+Math.max(x,y)<key}))continue;
  pairs++;const omit=(1<<i)|(1<<j), remain=new Set(C.filter((_,k)=>k!==i&&k!==j));
  const S=Array.from({length:512},()=>[]);
  for(let r=1;r<512;r++){
   const M=(1<<27)-1&~(W[r]|omit);
   const rw=pop(W[r]&~omit);
   if(rw<6||rw>9)continue;
   const B=[];let bad=false;
   for(let u=1;u<512;u++)if(u!==r){
    const z=pop(W[u]&M);
    if(z<5){bad=true;break;}
    if(z===5)B.push(u);
   }
   if(bad)continue;
   if(rw>9)continue;
   for(let x=1;x<512;x++)if(!remain.has(x)){
    if(p[x&r]&&(B.length||rw===9))continue;
    if(B.every(u=>p[u&x]))S[x].push(r);
   }
  }
  let max=0;for(let x=1;x<512;x++)if(S[x].length){tested++;const v=rank(S[x]);if(v>=9){viable++;witness={b,a,d,x,S:S[x]};}max=Math.max(max,v);}
  h[max]=(h[max]||0)+1;hist[max]=(hist[max]||0)+1;best=Math.max(best,max);
 }
 records.push(h);
}
return {pairs,tested,viable,best,hist,records,witness};
})();
if(banks.length!==12||r.pairs!==468||r.tested!==178818||r.viable||
   r.best!==4||r.hist[3]!==462||r.hist[4]!==6)throw Error(JSON.stringify(r));
console.log(r);
```
