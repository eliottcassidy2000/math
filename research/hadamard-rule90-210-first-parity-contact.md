# Rule 90 and Rule 210: exact first contact for every finite seed

This extends the [archived single-seed equivalence and mixed-rim retraction](https://github.com/eliottcassidy2000/math/blob/adb5db39dab6632fb926b55450458636ca81e9e6/05-knowledge/results/littlewood_rule210_mixed_seed_left_right_rim_transient_20261211.md) to an exact *first spatial disagreement* on the entire line, before any projection to a rim. It is a public finite-seed cellular-automaton result, not a claim about the Rule 30 prizes or the integer Gilbreath wall.

## Nearest opposite parities give the entire first difference row

Let the common finite support be A, and use Wolfram's local input order (left, center, right). Rule 90 is L XOR R; Rule 210 is L XOR (R AND NOT C). Thus the update differences on a common row are exactly at positions whose center and right inputs are both 1.

If A sits in one parity, Rules 90 and 210 agree forever. Otherwise let δ=2d+1 be the least distance between an even and an odd member of A. The first differing row is **t=d+1=(δ+1)/2**. Its entire XOR support is

```
{ (x+y−1)/2 : x,y in A, y−x=δ }.
```

Under Rule 90 each t-step dependence interval at site z consists of sites congruent to z−t mod 2 and within distance t. If neighboring sites are both occupied at time t, choose a contributing seed for each. They have opposite parities and distance at most 2t+1. Therefore no adjacency can occur before t=d. At t=d equality forces the seeds to be the two outside endpoints of the two cones. Conversely any nearest pair x<y has no occupied site strictly between x and y, since each intermediate site would be closer to one of the two opposite parities. Thus the two dependency cones at the indicated adjacent sites each have exactly one seed, at an extreme path of coefficient 1. The adjacent pair is present, without XOR cancellation. This proves both the first time and the full mask. Only consecutive members of the ordered support need be inspected.

## All 256 rules on the impulse; first separation of the matching family

For an impulse, Rule 90 visits exactly 000,001,010,100,101 as local triples: the first four appear at t=0, 101 at t=1, and the occupied sites always share one parity. The 256 rules split into **240** differing on row 1, **8** first differing on row 2, and **8** agreeing forever. The last family is 18,26,82,90,146,154,210,218, obtained by any toggles of 011,110,111.

For mixed support with δ≥3, the first contact row has no 111: two adjacent contacts would correspond to two nearest pairs whose left endpoints are consecutive, violating minimal δ. Each contact is therefore isolated as a pair, exposing one 011 and one 110. Every member toggling either entry separates on row d+1, with the first difference at the respective left or right contact endpoint (or both). Rule 218 alone asks for the first 111 rather than the first adjacency; the census below checks small seeds but is not an all-seed proof for that case. When δ=1, the displayed Rule 210 formula still holds, including initial 111.

## Exact count of delayed seeds

Let A_n(d) count binary words of width n, zeros allowed at both ends, for which Rules 90 and 210 agree through row d. The forbidden event is an odd gap between consecutive ones smaller than 2d+1. The allowed gap series is G_d(z)=(z²+z^(2d+1))/(1−z²), so
```
sum_n A_n(d) z^n = 1/(1−z) + z/((1−z)^2 (1−G_d(z))).
```
The two padding factors and each successive gap are independently recorded in this ordinary generating function. This is the same dependency-cone logic as the Gilbreath staircase, but here endpoint parity and nearest contact already determine exact first loss. It does not transfer integer magnitude control to a prime-gap array.

## Independent direct stepping replay

```js
function test(n=13){
const equiv=[90,82,26,18,218,210,154,146],bit=(s,i)=>Number((s>>BigInt(i))&1n); 
const E=(s,r,max)=>{let out=0n;for(let i=0;i<=max;i++){let a=(i?bit(s,i-1):0)*4+bit(s,i)*2+bit(s,i+1);if((r>>a)&1)out|=1n<<BigInt(i)}return out};
let N=0, T=0,M=0,w=[],miss=[];
for(let pat=1;pat<(1<<n);pat++){
 let idx=[];for(let i=0;i<n;i++)if((pat>>i)&1)idx.push(i);
 let delta=Infinity,pairs=[];for(let i=0;i+1<idx.length;i++)if((idx[i+1]-idx[i])%2){let o=idx[i+1]-idx[i];if(o<delta){delta=o;pairs=[]}if(o===delta)pairs.push(idx[i]+idx[i+1])}
 const d=isFinite(delta)?(delta-1)/2:0;
 let s=BigInt(pat)<<BigInt(n+3);
 for(let t=0;t<=d;t++){
  let dif=0n;const max=3*n+8;
  const nxt=E(s,90,max);
  if(t===d&&isFinite(delta))for(let x of pairs)dif|=1n<<BigInt((x-1)/2+n+3);
  if((nxt^E(s,210,max))!==dif)throw Error(JSON.stringify([pat,t,d,"210"]));
  if(isFinite(delta)&&delta>1&&(nxt^E(s,26,max))!==(dif<<1n))throw Error("26");
  N++;s=nxt;
 }
 if(isFinite(delta)){M++;
  s=BigInt(pat)<<128n;let t=0;
  for(;t<64;t++){if((s&(s>>1n)&(s>>2n))!==0n)break;s=(s>>1n)^(s<<1n)}
  if(t===64)miss.push(pat);
  if(t>T) {T=t;w=[pat]} else if(t===T)w.push(pat);
 }
}
return {n,N,M,tripleLatest:T,tripleWitnesses:w.slice(0,20),miss:miss.slice(0,20),nmiss:miss.length}
}
const got=test(13);
if(got.N!==8762||got.M!==8001||got.nmiss!==0)throw Error("census");
const ts=Array.from({length:256},(_,r)=>((r^90)&23)?1:((r^90)&32)?2:0);
if(ts.filter(x=>x===1).length!==240||ts.filter(x=>x===2).length!==8)throw Error("rules");
console.log(got);
```
