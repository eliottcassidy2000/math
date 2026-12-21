# Two Gilbreath rows and raw seam reports: exact two- and three-lie budgets

Use the [64 actual consecutive-prime blocks with identical shores](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md). Allow each of their six unknown raw bits, seven depth-13 cells, and six depth-14 cells to be queried once; each query returns parity. The target is the four-phase depth-13 word, not the integer heights.

| Wrong bits | Flagged erasures | Adaptive | Fixed |
|---:|---:|---:|---:|
| 1 | 0 | 6 | 6 |
| 1 | 1 | 7 | 8 |
| 2 | 0 | **9** | **10** |
| 3 | 0 | **14** | **17** |

The two-lie adaptive nine-read strategy needs at most three depth-14 reports per branch, even **without** raw reports. Two depth-14 reports cannot attain nine, even when all raw reports are allowed. The fixed 17-read bank is unique: read all 13 output cells at both depths, and the four raw bits incident to the singleton phase in the doubled-edge square. Three lies are impossible without raw reports, even with feedback: two candidates have two-row distance six and can answer along the same transcript with three discrepancies each. This result stops at depth 14, unlike [Nemenyi's depth-15 check](https://github.com/eliottcassidy2000/math/blob/c089378aeba719e60d28999192d2c8551b594d92/research/nemenyi-gilbreath-next-row-checks-sharp-phase-budget.md); the seven/eight mixed-fault line agrees with [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/04ff3a21e174462dc86b5f3395167149547902da/concepts/marked-path-jet-comparison/gilbreath-two-row-one-lie-one-erasure-seven-eight.md).

## Exact distance and decision tests

A next-row report is the XOR of two adjacent phases. For an even, nonempty flipped phase set U, the fixed-bank distance is the number of chosen depth-13 reports in U, plus the number of chosen adjacent XORs crossing its boundary, plus the minimum weight of a raw U-join. Here the six raw bits are edges of the doubled square; a read edge costs one, an unread edge costs zero. For a pair U the raw term is a shortest path. For all four phases it is the smaller of the two opposite-edge matchings. Taking the minimum over the seven sets U gives the bank distance.

In particular, to reach distance seven, use both pairs of adjacent phases containing singleton phase 3. Each can change at most three depth-13 reports, three depth-14 reports, and one report along a direct raw edge. Thus all those depth-13 and depth-14 reports are required. Both raw edge bundles incident to phase 3 must be fully read. If only one copy of phase 1 is read, the two other raw edges are required as well, costing at least 18. Using both copies of phase 1 instead gives exactly 17 and meets every distance bound. Full-bank distance is still only seven.

The adaptive replay tracks possible raw tapes at each exact lie count. Two raw tapes with different outputs must have disjoint answer sets at a success leaf. A safe pruning rule picks one representative per possible output, the one with most remaining lies. At a depth-d binary subtree those representatives need disjoint sets of at least sum_{j<=r} binom(d,j) transcripts each, with their own remaining r. This rule is also the unrestricted lower bound for nine in the two-lie case: eight output lanes at eight queries would require 8(1+8+28)>256 transcripts. The fourteen-read result for three lies is the exact finite search, not the sphere bound alone.

## Replay

The data rows below list raw six-bit input, depth-13 word, and depth-14 word as binary integers. The source note gives all roots and independently checks the actual prime blocks; the last field is obtained by the exact parity identity (y xor (y>>1))&63.
```js
const F=[[0,115,10],[1,63,32],[2,106,31],[3,38,53],[4,64,32],[5,12,10],[6,89,53],[7,21,31],[8,21,31],[9,89,53],[10,12,10],[11,64,32],[12,38,53],[13,106,31],[14,63,32],[15,115,10],[16,63,32],[17,115,10],[18,38,53],[19,106,31],[20,12,10],[21,64,32],[22,21,31],[23,89,53],[24,89,53],[25,21,31],[26,64,32],[27,12,10],[28,106,31],[29,38,53],[30,115,10],[31,63,32],[32,106,31],[33,38,53],[34,115,10],[35,63,32],[36,89,53],[37,21,31],[38,64,32],[39,12,10],[40,12,10],[41,64,32],[42,21,31],[43,89,53],[44,63,32],[45,115,10],[46,38,53],[47,106,31],[48,38,53],[49,106,31],[50,63,32],[51,115,10],[52,21,31],[53,89,53],[54,12,10],[55,64,32],[56,64,32],[57,12,10],[58,89,53],[59,21,31],[60,115,10],[61,63,32],[62,106,31],[63,38,53]];
const dif=F.filter(([,y])=>y!==F[0][1]).map(([x,y,z])=>x|((y^F[0][1])<<6)|((z^F[0][2])<<13));
const pop=w=>{w-=w>>>1&0x55555555;w=(w&0x33333333)+(w>>>2&0x33333333);return (((w+(w>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const b=Array.from({length:9},()=>[20,0,0]);
for(let m=1;m<1<<19;m++){
 const n=pop(m);let d=19;
 for(const x of dif){const z=pop(m&x);if(z<d)d=z;if(!d)break;}
 for(let k=1;k<=d;k++){if(b[k][0]>n)b[k]=[n,0,m];if(b[k][0]===n)b[k][1]++;}
}
if(JSON.stringify(b)!=="[[20,0,0],[3,155,448],[4,62,960],[6,72,25536],[8,99,30656],[10,18,128960],[12,2,522176],[17,1,524275],[20,0,0]]")throw Error("fixed");
const search=(F,E,H,D,budget,withRaw)=>{
const A=(1n<<64n)-1n;
const T=[...(withRaw?Array.from({length:6},(_,i)=>[0,i,1]):[]), ...[2,2,2,1].map((k,i)=>[1,i,k]),[2,0,3],[2,1,3]];
const Q=T.map(([k,i])=>F.reduce((b,v,j)=>b|(((v[k]>>i)&1)?1n<<BigInt(j):0n),0n));
const Z=[...new Set(F.map(x=>x[1]))].map(v=>F.reduce((b,[,y],i)=>b|(v===y?1n<<BigInt(i):0n),0n));
const C=Array.from({length:D+1},(_,d)=>Array.from({length:E+1},(_,i)=>{let a=1,c=1;for(let j=1;j<=i;j++){c=c*(d-j+1)/j;a+=c;}return a;}));
const M=new Set(), init=T.reduce((a,t,i)=>a|(t[2]<<(2*i)),0);
function solve(S,B,d,h,c){
 let need=0,classes=0;
 for(const z of Z)for(let i=0;i<=E;i++)if(z&S[i]){need+=C[d][E-i];classes++;break;}
 if(classes<=1)return true;if(!d||need>(1<<d))return false;
 const k=[...S,B,d,h,c].join();if(M.has(k))return false;
 for(let i=0;i<T.length;i++)if((B>>(2*i)&3)&&(T[i][0]!=2||c)){
  const q=Q[i],p=A^q,nB=B-(1<<(2*i)),b=c-(T[i][0]===2);
  if(h&&!solve(S,nB,d-1,h-1,b))continue;
  if(solve(S.map((x,j)=>(x&q)|(j?S[j-1]&p:0n)),nB,d-1,h,b)&&
     solve(S.map((x,j)=>(x&p)|(j?S[j-1]&q:0n)),nB,d-1,h,b))return true;
 }
 M.add(k);return false;
}
return [solve([A,...Array(E).fill(0n)],init,D,H,budget),M.size];};
const cases=[[1,0,6,1,false,true],[1,1,7,2,false,true],[2,0,9,3,false,true],
 [2,0,9,2,true,false],[3,0,13,6,true,false],[3,0,14,6,true,true]];
for(const c of cases){const expected=c.pop();if(search(F,...c)[0]!==expected)throw Error(c);}
```

All statements concern decoding on finite bulk windows of actual primes. They neither prove the leading wall nor identify exact output magnitudes.
