# Several hot appends after a terminal erasure face

The [one-append erasure-face enumerator](https://github.com/eliottcassidy2000/each-problem/blob/e6818b6e433b27a212c4cf1416307479322ca150/gilbreath/hot-first-append-erased-terminal-face-weight-enumerator.md) groups candidates by original suffix weight. That does not determine cooling on the second append, even if the first endpoint is already binary. Here is an exact small-frontier method giving the joint integer endpoint histogram for any prescribed finite incoming carry word.

## Affine list and its true overlap width

Use a binary starting suffix of width L=2^k, the known incoming parity offset, and a consistent raw report after erasing the terminal ages {A+S:S⊆B}, with disjoint bit sets A and B. Fix any consistent baseline suffix x. Inverting Pascal gives an independent toggle on each group G_S={S+U:U⊆A}, as in the one-append proof. There are 2^|B| independent toggles. A toggle becomes live on its first site S and expires on its last site S+A (the letters also denote binary integers).

For A≠0, let h be the position of the highest set bit of A, counted from zero. The maximum number of simultaneously live toggles across a cut is **2 to the number of B bits strictly below h**. Indeed, different assignments to the B bits above h place all their groups in disjoint aligned intervals of length 2^(h+1); within each such interval every minimum occurs below its midpoint and every maximum occurs at or beyond it. All the lower B assignments are therefore live at the midpoint and nowhere are there more. For A=0 a toggle is a singleton and none persists across a cut. In particular 2^(2^|B|) completions require no exhaustive enumeration when these address blocks do not interleave much.

## Exact integer transducer

Supply d incoming integers c_1,…,c_d and put H=max(1,c_1,…,c_d). At column zero the vector is (c_1,…,c_d). At an original suffix column j with selected bit x_j, update all entries simultaneously:
```
s'_1 = |s_1 − x_j|,
s'_i = |s_i − s_(i−1)|    for 2≤i≤d.
```
This is the recurrence for the d appended rows evaluated on their shared columns. After the L original columns, s_1 has reached its endpoint but later rows are longer. For a=1,…,d−1 do the same update only to entries with i>a, leaving all earlier endpoints frozen. This triangular tail gives exactly the d endpoints in their respective final columns. All state coordinates stay between zero and H.

While sweeping, branch on a toggle at its first site, preserve its bit through its last site, and sum counts whenever the carry vector and live toggle assignments agree. Such states have identical remaining evaluations for each future sequence of new toggles, by the deterministic recurrence. The method uses at most (H+1)^d · 2^F states at each cut, F the exact overlap width above, versus a number of suffix completions double-exponential in |B|. It computes a histogram of all endpoint vectors, so for instance keeping only vectors with all coordinates ≤1 certifies how many candidates cool at every specified endpoint. Actual intermediate rows are not required to stay binary.

At width four, take A=1, B=2, baseline 0010 (in increasing index order), and incoming carries (3,8). The four candidates give endpoints (2,1), (2,0), (0,2), (0,1), once each. The last two agree on the first endpoint exactly, yet one fails the second endpoint and one passes. The first-endpoint weight histogram cannot settle that question. At width 1024, taking A=1 and all nine higher bits in B gives 2^512 candidate suffixes but only one toggle across any cut.

The [sparse hot transport](https://github.com/eliottcassidy2000/math/blob/af0a14aa7d5ef6316e729ca4262e681e9822be26/research/gilbreath-exact-sparse-hot-carry-transport.md) compresses the row direction of a *known* suffix; here the carry state compresses the candidate lists in the column direction, retaining correlations discarded by coordinatewise interval bounds. The archived [fixed-cut Pascal versus marked return](https://github.com/eliottcassidy2000/abstract-structures/blob/cf2af77d381ad8480f239c452e5bd7a2df7af6a8/abstract-concepts/gilbreath-boundary-memory-norm-nullity-spectrum.md) also distinguishes the list size from the condition selecting a realized trace. None of these criteria supplies the carries on infinite consecutive primes.

## Replay

```js
function front(bits,A,B,c){
 let L=bits.length,dp=new Map([["0|"+c.join(","),[0n,c,1n]]]),peak=1;
 for(let j=0;j<L;j++){
  let out=new Map(),tag=1n<<BigInt(j&B),inside=(j&~(A|B))===0;
  for(let [mask,state,count] of dp.values()){
   let start=inside&&(j&A)===0,end=inside&&(j&A)===A;
   const alternatives=start?[0,1]:[inside&&((mask&tag)!==0n)?1:0];
   for(let v of alternatives){
    let b=bits[j]^v,s=state.map((x,i)=>Math.abs(x-(i?state[i-1]:b)));
    let m=end?mask&~tag:start&&v?mask|tag:mask;
    let k=m+"|"+s.join(","),z=out.get(k);
    if(z)z[2]+=count;else out.set(k,[m,s,count]);
   }
  }
  dp=out;peak=Math.max(peak,dp.size);
 }
 let ret=new Map();
 for(let [,s,count] of dp.values()){
  for(let a=1;a<s.length;a++)for(let k=s.length-1;k>=a;k--)s[k]=Math.abs(s[k]-s[k-1]);
  let key=s.join(",");ret.set(key,(ret.get(key)||0n)+count);
 }
 return {ret,peak};
}
function brute(bits,A,B,c){
 let bs=bits.map((_,j)=>j).filter(j=>(j&~B)===0),ret=new Map();
 for(let mask=0;mask<2**bs.length;mask++){
  let x=bits.map((v,j)=>v^(((j&~(A|B))===0)?(mask>>bs.indexOf(j&B))&1:0)),s=[];
  for(let ci of c){let y=[ci];for(let b of x)y.push(Math.abs(y.at(-1)-b));x=y;s.push(y.at(-1));}
  let k=s.join(",");ret.set(k,(ret.get(k)||0n)+1n);
 }return ret;
}
let rng=453,rand=(n)=> (rng=(Math.imul(rng,1664525)+1013904223)>>>0)>>>16%n;
let checks=0;
for(let L of [1,2,4,8,16]) for(let A=0;A<L;A++) for(let B=0;B<L;B++) if(!(A&B))
 for(let t=0;t<12;t++){
  let x=Array.from({length:L},()=>rand(32)&1),c=Array.from({length:1+t%4},()=>rand(32)%10);
  let a=front(x,A,B,c).ret,b=brute(x,A,B,c);
  if(a.size!==b.size||[...a].some(([k,v])=>b.get(k)!==v))throw Error([L,A,B,c]);
  checks++;
 }
console.log(checks); // 1452
```
