# Thirteen fixed probes identify every valid Selfridge address after two Rule 90 rounds

The [cover atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/88ac100bc7212434b8ce4920248e510f6b4dab97/concepts/guarded-ternary-allocation/selfridge-parity-address-decoder.md) explains the 144 valid seven-prime cover addresses. The [structural decoder](https://github.com/eliottcassidy2000/math/commit/b104f1d3b22b855f8dbff5e5958fbc3eb5b19c18) proves a full snapshot suffices after evolution. [Raw fixed probes](https://github.com/eliottcassidy2000/math/commit/af915487667c7723e9bf245b3c808848d69811df) need 24 positions; [adaptive probes](https://github.com/eliottcassidy2000/math/commit/665cc1629b24985edf2d4b06e858978416b6f72d) need eight. Here the probes are fixed in advance, and the snapshot is taken after exactly two rounds.

**Exact result.** Thirteen positions are necessary and sufficient. One optimal set in zero-based indexing is
```
0,2,3,5,7,8,10,13,15,16,18,19,21.
```
There are exactly **3,240** optimal sets, forming 44 dihedral orbits of size 72 and two of size 36. This applies to promised valid inputs; it does not distinguish all valid and invalid multipliers.

## Lower bound and finite certificate

Read the scalar XOR word of the seven named residue classes on the 36-cycle. To distinguish all valid inputs, a probe set must hit every support of a difference of two evolved words. At time zero, all 36 differences supported on two points in the same triple {i,i+12,i+24} occur (the replay checks just this property; it also follows from the raw fixed-probe proof). Write S for the shift and T=S+S^-1. In characteristic two, T²=S²+S^-2. The images of the three single impulses in each input triple have pairwise disjoint two-point supports in its output rail modulo 4. Thus on that rail, to hit all three pairwise unions, at least two of the three two-point supports must be hit.

Each output rail receives three input triples, and each output coordinate hits only two of their impulse supports. It follows that at least three probes are needed on **each** rail. If only twelve are used, each rail must use one of nine possible triples of positions (check the nine local pair-difference masks). At most 9⁴ combinations remain. The exact replay rejects them all against the remaining measured differences, and counts the schedules of size 13 by repeating with one extra probe on one rail. Larger supports that contain another difference support can be ignored without changing the hitting test.

The same bound and count apply at any time 2+14j, j≥0, with the probes shifted by 18j. In the 36-site ring, T¹⁶=S¹⁶+S⁻¹⁶=S¹⁶+S²⁰=S¹⁸ T². Thus T¹⁴ acts as shift by 18 on the post-two-round image. This is only a claim at the indicated phases, not the optimum at other times.

## Standalone exact replay

```js
const M=(1n<<36n)-1n,Q=[2,4,3,12,18,36,9];
const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
const B=Q.map(d=>Array.from({length:d},(_,i)=>{
 let r=0n;for(let u=i;u<36;u+=d)r|=1n<<BigInt(u);return r;
}));
const tail=Q.map((_,i)=>Q.slice(i).reduce((s,d)=>s+36/d,0)).concat(0);
const W=[];
function go(i,u,v){
 if(pc(M^u)>tail[i])return;
 if(i===B.length){W.push(v);return;}
 for(const x of B[i])go(i+1,u|x,v^x);
}
go(0,0n,0n);
const diffs=w=>[...new Set(w.flatMap((x,i)=>w.slice(i+1).map(y=>x^y)))];
const raw=new Set(diffs(W));
if(W.length!==144||raw.has(0n))throw Error("words");
for(let i=0;i<12;i++)for(let u=0;u<3;u++)for(let v=u+1;v<3;v++)
 if(!raw.has((1n<<BigInt(i+12*u))|(1n<<BigInt(i+12*v))))throw Error("missing pair");
const rot=(x,k)=>((x<<BigInt(k))|(x>>BigInt(36-k)))&M;
const T2=x=>rot(x,2)^rot(x,34);
const D=diffs(W.map(T2)).sort((a,b)=>pc(a)-pc(b)),small=[];
if(D[0]===0n)throw Error("alias");
for(const x of D)if(!small.some(y=>(x&y)===y))small.push(x);
const rail=[],choices=[];
for(let r=0;r<4;r++){
 const bits=Array.from({length:9},(_,i)=>1n<<BigInt(r+4*i));
 const full=bits.reduce((a,b)=>a|b,0n);rail.push(full);
 const local=small.filter(g=>(g&full)===g);
 const c=Array.from({length:10},()=>[]);
 for(let y=0;y<512;y++){
  const x=bits.reduce((a,b,i)=>a|((y>>i&1)?b:0n),0n);
  if(local.every(g=>g&x))c[pc(x)].push(x);
 }
 if(c[0].length+c[1].length+c[2].length!==0||c[3].length!==9)throw Error("local");
 choices.push(c);
}
function schedules(n){
 const ans=new Set;
 function walk(r,b,left,s){
  if(r===4){if(b===0&&!left.length)ans.add(s);return;}
  const later=rail.slice(r+1).reduce((a,z)=>a|z,0n);
  const now=left.filter(x=>!(x&later));
  for(let k=3;k<=Math.min(9,b-3*(3-r));k++)
   for(const x of choices[r][k])if(now.every(g=>g&x))
    walk(r+1,b-k,left.filter(g=>!(g&x)),s|x);
 }
 walk(0,n,small,0n);return ans;
}
const A=schedules(13),S=[0,2,3,5,7,8,10,13,15,16,18,19,21]
 .reduce((a,i)=>a|(1n<<BigInt(i)),0n);
if(schedules(12).size||A.size!==3240||!A.has(S))throw Error("optimum");
const reverse=x=>{let y=0n;for(let i=0;i<36;i++)if((x>>BigInt(i))&1n)y|=1n<<BigInt((36-i)%36);return y;};
const seen=new Set(),H={};
for(const x of A)if(!seen.has(x)){
 const orb=new Set;
 for(let k=0;k<36;k++){orb.add(rot(x,k));orb.add(rot(reverse(x),k));}
 for(const y of orb){if(!A.has(y))throw Error("reflection not closed");seen.add(y);}
 H[orb.size]=(H[orb.size]??0)+1;
}
if(H[36]!==2||H[72]!==44)throw Error("orbits");
```
