# A203069: directed separator search through nine-prime corrections

Starting from [Gauss's seven-order tables and finite-block reach certificate](https://github.com/eliottcassidy2000/math/tree/94868fa477083fe251e698287860764873528a61/research/a203069_local_reach_and_seventh_order_blindness_20261213), use the order of the blockers to grow the cutoff at each gap instead of imposing the same cutoff on all gaps. This gives **53 eighth-order and 60 ninth-order** admissible nonzero coefficient pairs. After the ninth-order correction the joint remainder for the missed-prime and missed-sum counts is **O(Y/log¹⁰Y)**. The statement expands the counts in actual prime-tuple statistics without estimating those statistics from below.

| Order | Raw asymmetric patterns | Admissible patterns | Certified reach | Nonzero pairs |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 6 | 1 |
| 2 | 3 | 3 | 8 | 2 |
| 3 | 12 | 9 | 10 | 4 |
| 4 | 60 | 29 | 12 | 7 |
| 5 | 360 | 108 | 14 | 14 |
| 6 | 2,520 | 415 | 16 | 24 |
| 7 | 20,160 | 1,679 | 18 | 41 |
| 8 | 181,440 | 7,647 | 20 | 53 |
| 9 | 1,814,400 | 37,249 | 22 | 60 |

For example, at ninth order the gap pattern (2,4,2,4,6,2,6,6) contributes (+1,−2), whereas (2,4,6,2,6,4,2,6) contributes (+2,0). The signs belong to alternating subset corrections, not to the nonnegative raw missed counts of a single tuple.

## Directed separator lemma

Work in Gauss's normalized even sum coordinates and write R_j for the maximum excess reach of feeds with at most j blockers. Excess reach means the maximum of the last tested sum through synchronization and twice the reset step, minus the last blocker. If the j-th gap in a normalized block exceeds R_j, then the left feed has stopped, in natural order, before it could read the first blocker of the right feed. It stays natural up to the first right blocker. From then on its choices cannot test smaller sums than the first right blocker: all earlier labels are already used, and the preceding value is no less than the last such label. Thus there is no backward alteration of the left missed sums. The profile is additive. The same argument applies to every subset of the two sides since the left subset has at most j members and its last blocker can only move left. Consequently Boolean Möbius inversion gives zero for the whole block across that gap.

The lemma is also a certificate for the reaches themselves. If a k-block has such a gap, the reset at or past its last blocker is inherited from a strictly smaller right block. The left reach is before the first right blocker and cannot increase the whole reach. Hence one can induct on k, inspecting only blocks with gap j at most R_j; all other k-blocks inherit a reach bound already certified. Initialize each new maximum with the previous one. For admissibility, at orders through nine only 3, 5, and 7 can obstruct these even patterns (parity is already accounted for). The replay computes reach on **all** patterns before excluding those obstructed by a small prime. In particular the certified reaches 20 and 22 are unfiltered abstract-feed bounds, not guesses from the prime patterns alone.

The [connected expansion and sieve error argument](https://github.com/eliottcassidy2000/math/blob/5febafc5a010240de6a3d4eb18ab433a97d77b70/05-knowledge/results/a203069-fifth-order-prime-query-and-48-cutoff.md) applies with order nine in place of five: actual prime clusters use the proven gap-48 separation, and every member of a discarded larger cluster lies in a bounded-width ten-tuple. The [Green–Tao upper-bound sieve](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf#page=5) controls the total contribution of all such ten-tuples. The finite search for individual coefficients uses the shorter directional bounds above, not a claim that arbitrary actual clusters reset at 22.

## Staircase insertion coordinates for the raw search

At these orders each certified bound is R_j=2j+4. Hence each half-gap has j+2 possible values, and the raw pattern count is (k+1)!/2. More strongly, start from the ordered list [1,2] and insert label j+2 in position g_j/2 (one-indexed). This bijects the raw pattern set with permutations of k+1 labels in which 1 precedes 2: reverse it by deleting the largest remaining label and reading its position. The connection to the [archived staircase tournament coordinates](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/05-knowledge/results/staircase_young_s164.out) is a labeled insertion chart; it is not a bijection with arbitrary bit tilings or with admissible prime patterns. The wheel and Möbius filters live on the insertion digits, not on unmarked tournaments.

## Replay and full tables

The greedy simulator and direct subset inversion are from Gauss's linked replay; the asymmetric enumeration and new tables are below. The last two expected arrays list successive gaps followed by the coefficients for H and U.

```js
const A=new Uint8Array(512), S=new Uint8Array(1024),cache=new Map();
function profile(B){
 if(!B.length)return [0,0,0];
 B=B.map(b=>b-B[0]);const key=B.join(',');
 if(cache.has(key))return cache.get(key);
 const last=B.at(-1);A.fill(0);S.fill(0);let x=-1,mx=-1,hi=-1,lo=[0,1];
 for(let i=0;i<=last/2+100;i++){
  const p=i&1;
  for(let j=lo[p];;j+=2){
   if(A[j])continue;
   const s=x+j+1;S[s]=1;mx=Math.max(mx,s);
   if(B.includes(s))continue;
   A[j]=1;x=j;hi=Math.max(hi,j);
   while(A[lo[p]])lo[p]+=2;
   break;
  }
  if(i===x&&i===hi&&2*i>=last){
   let U=0;for(let u=0;u<=i;u++)U+=1-S[2*u];
   const z=[B.reduce((a,b)=>a+1-S[b],0),U,Math.max(2*i,mx)-last];
   cache.set(key,z);return z;
  }
 }
 throw Error('reset '+B);
}
function delta(B){
 const f=profile(B), z=[0,0],n=B.length;
 for(let m=1;m<1<<n;m++){
  const C=B.filter((_,i)=>m>>i&1), sign=(n-C.length)%2?-1:1;
  const v=profile(C);z[0]+=sign*v[0];z[1]+=sign*v[1];
 }
 return [z[0],z[1],f[2]];
}

const reaches=[0], wheel=[3,5,7];
function* stamps(k,B=[0]){
 const j=B.length;
 if(j===k){yield B;return;}
 for(let g=2;g<=reaches[j];g+=2)yield*stamps(k,[...B,B.at(-1)+g]);
}
const results=[];
for(let k=1;k<=9;k++){
 let raw=0,checked=0,rows=[],R=reaches[k-1];
 for(const b of stamps(k)){
  raw++;R=Math.max(R,profile(b)[2]);
  if(!wheel.every(p=>new Set(b.map(x=>x%p)).size<p))continue;
  checked++;
  const [h,u]=delta(b);
  if(h||u)rows.push([b.slice(1).map((x,i)=>x-b[i]),h,u]);
 }
 reaches.push(R);results.push({k,raw,checked,R,rows});
 cache.clear();
}

const expectedCounts=[[1,1,6,1],[3,3,8,2],[12,9,10,4],[60,29,12,7],[360,108,14,14],[2520,415,16,24],[20160,1679,18,41],[181440,7647,20,53],[1814400,37249,22,60]];
const expectedLast=[[[[2,4,2,4,6,2,6],-1,2],[[2,4,2,4,8,6,4],0,1],[[2,4,2,4,8,6,6],-1,1],[[2,4,2,10,2,10,6],-1,1],[[2,4,2,10,8,4,2],1,-1],[[2,4,2,10,8,6,4],0,-1],[[2,4,2,12,6,4,2],-1,1],[[2,4,2,12,6,6,4],0,1],[[2,4,6,2,6,4,2],0,1],[[2,4,6,2,6,6,6],-1,0],[[2,4,6,2,10,2,4],1,0],[[2,4,6,2,10,6,6],1,-1],[[2,4,6,6,2,6,4],0,1],[[2,4,6,6,2,6,6],-1,1],[[2,4,6,8,4,2,6],-1,1],[[2,4,6,8,6,4,2],-1,1],[[2,4,6,8,6,6,4],0,1],[[2,4,6,8,6,6,6],-1,1],[[2,4,8,6,4,2,6],0,-1],[[2,4,8,6,6,4,2],1,-1],[[2,4,8,6,6,6,4],0,-1],[[4,2,4,2,4,8,6],-1,2],[[4,2,4,2,10,2,10],-1,1],[[4,2,4,2,12,6,4],0,1],[[4,2,4,6,2,6,4],1,0],[[4,2,4,6,2,6,6],0,1],[[4,2,4,6,2,10,6],1,-1],[[4,2,4,6,6,2,6],-1,1],[[4,2,4,6,8,4,2],-1,1],[[4,2,4,6,8,6,4],0,1],[[4,2,4,6,8,6,6],-1,1],[[4,2,4,8,6,4,2],1,0],[[4,2,4,8,6,6,4],0,-1],[[4,2,4,8,6,6,6],1,-1],[[6,2,4,6,2,6,4],1,0],[[6,2,4,6,2,6,6],0,1],[[6,2,4,6,2,10,6],1,-1],[[6,2,4,6,8,4,2],-1,1],[[6,2,4,6,8,6,4],0,1],[[6,2,4,6,8,6,6],-1,1],[[6,2,4,8,6,4,2],1,0],[[6,2,4,8,6,6,4],0,-1],[[6,2,4,8,6,6,6],1,-1],[[6,4,2,4,2,10,2],-1,0],[[6,4,2,4,6,2,6],-1,1],[[6,4,2,4,6,2,10],1,-1],[[6,4,2,4,6,6,2],-1,0],[[6,4,2,4,6,8,4],0,1],[[6,4,2,4,6,8,6],-1,1],[[6,4,2,4,8,6,4],0,-1],[[6,4,2,4,8,6,6],1,-1],[[6,6,4,2,4,6,8],-1,1],[[6,6,4,2,4,8,6],1,0]],[[[2,4,2,4,6,2,6,4],-1,-1],[[2,4,2,4,6,2,6,6],1,-2],[[2,4,2,4,8,6,4,2],1,-2],[[2,4,2,4,8,6,6,4],0,-1],[[2,4,2,10,2,10,2,4],1,0],[[2,4,2,10,2,10,6,6],1,-1],[[2,4,6,2,6,4,2,4],0,2],[[2,4,6,2,6,4,2,6],2,0],[[2,4,6,2,6,6,4,2],1,0],[[2,4,6,2,6,6,4,6],-1,0],[[2,4,6,2,6,6,6,4],0,-1],[[2,4,6,2,10,2,4,6],0,1],[[2,4,6,2,10,6,6,6],-1,1],[[2,4,6,6,2,6,4,2],1,-1],[[2,4,6,6,2,6,6,4],0,-1],[[2,4,6,6,2,6,6,6],1,-1],[[2,4,6,8,4,2,4,2],1,0],[[2,4,6,8,4,2,4,6],-1,0],[[2,4,6,8,6,4,2,6],1,-1],[[2,4,6,8,6,6,6,4],0,-1],[[2,4,8,6,4,2,4,2],0,1],[[2,4,8,6,4,2,4,6],0,1],[[4,2,4,2,4,8,6,4],0,-1],[[4,2,4,2,10,2,10,6],1,-1],[[4,2,4,6,2,6,4,2],0,-1],[[4,2,4,6,2,6,6,6],1,0],[[4,2,4,6,2,10,2,4],-1,0],[[4,2,4,6,2,10,6,6],-1,1],[[4,2,4,6,6,2,6,4],0,-1],[[4,2,4,6,6,2,6,6],1,-1],[[4,2,4,6,8,4,2,6],1,-1],[[4,2,4,6,8,6,4,2],1,-1],[[4,2,4,6,8,6,6,6],1,-1],[[4,2,4,8,6,4,2,6],0,1],[[4,2,4,8,6,6,4,2],-1,1],[[6,2,4,6,2,6,4,2],0,-1],[[6,2,4,6,2,6,6,6],1,0],[[6,2,4,6,2,10,2,4],-1,0],[[6,2,4,6,2,10,6,6],-1,1],[[6,2,4,6,8,6,4,2],1,-1],[[6,2,4,6,8,6,6,4],0,-1],[[6,2,4,8,6,6,4,2],-1,1],[[6,2,4,8,6,6,6,4],0,1],[[6,4,2,4,2,10,2,10],1,-1],[[6,4,2,4,6,2,6,4],-1,0],[[6,4,2,4,6,2,6,6],0,-1],[[6,4,2,4,6,2,10,6],-1,1],[[6,4,2,4,6,6,2,6],1,-1],[[6,4,2,4,6,8,4,2],1,-1],[[6,4,2,4,6,8,6,4],0,-1],[[6,4,2,4,6,8,6,6],1,-1],[[6,4,2,4,8,6,4,2],-1,0],[[6,4,2,4,8,6,6,4],0,1],[[6,4,2,4,8,6,6,6],-1,1],[[6,6,4,2,4,6,2,6],1,-1],[[6,6,4,2,4,6,2,10],-1,1],[[6,6,4,2,4,6,8,4],0,-1],[[6,6,4,2,4,6,8,6],1,-1],[[6,6,4,2,4,8,6,4],0,1],[[6,6,4,2,4,8,6,6],-1,1]]];
if(JSON.stringify(results.map(({raw,checked,R,rows})=>[raw,checked,R,rows.length]))!==JSON.stringify(expectedCounts))throw Error("count discrepancy");
if(JSON.stringify(results.slice(7).map(x=>x.rows))!==JSON.stringify(expectedLast))throw Error("entry discrepancy");
console.log(JSON.stringify(results.slice(7)));
```
