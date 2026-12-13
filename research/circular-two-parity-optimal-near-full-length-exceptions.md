# Two parity reads in an optimal near-full circular bank: precisely widths 5 and 9 fail

**Proved.** Take exactly two mod-2 reads and n−3 mod-3 reads on a binary n-circle, every window of length n−1 or n−2. For n>=5, this bank can be injective **iff n is neither 5 nor 9**. Thus the [n−1 endpoint-tree lower bound](https://github.com/eliottcassidy2000/math/commit/a294533c2c70fa33b442c53128a638e45a235863) is attained with two parity reads at every other width, with a ternary kernel of rank three. This realizes the [rank-three two-mask idea](https://github.com/eliottcassidy2000/abstract-structures/commit/bade23d89b7f1c9c79d10adc5525ba9940c32d68) by physical almost-full windows; unrestricted masks do not by themselves supply a circular layout.

## Translate each read into its omitted site or pair

On a collision let δ be the signed difference tape and T its total mod 3. Reading the complement of one site imposes δ_i=T for that omitted site. Reading the complement of two adjacent sites imposes δ_i+δ_(i+1)=T. Hence a chain of pair omissions alternates as (X,T−X,X,…). An anchored singleton may be used by itself, with value T, or joined to one or two adjacent zeros using pair omissions. The locked blocks (T), (T,0), (0,T,0) each hold one T and use exactly one omitted window per site.

The binary parity of a signed difference is its nonzero indicator as a ternary symbol. For two parity windows their XOR is the parity of the symmetric difference of their omissions.

## Widths 6, 7, 8 and all widths at least 12

Reserve consecutive sites with forms
`(Y,Z,X,T−X,X)`. The first two are separate unanchored singletons; the last three are a free chain, using its two adjacent pair omissions. Fill the remaining s=n−5 sites with K locked blocks from above, K≡1 mod 6. Such blocks exist exactly for s in the union of the intervals [K,3K] over K=1,7,13,…, which contains 1,2,3 and every s>=7. Their total is KT. Since the whole tape sums to T, the remaining constraint is Y=−KT−X.

For the parity windows omit the adjacent pair (Z,X) and the singleton consisting of that same X. A collision must then have Z=0. The singleton-omitting parity window reduces to the sum of the nonzero indicators of **T,X,T−X,T+X**: there are K odd copies of T, one X remains, and Y=−T−X. These are the four projective directions in two variables. If (T,X) is nonzero, exactly three directions read one. Thus no nonzero collision survives. The bank has 2+s=n−3 arithmetic windows and two parity windows.

## Widths 10 and 11

In cyclic order use the blocks
[
 (X),quad(Y,T-Y,Y),quad (T),quad
 (Z,T-Z,Z,T-Z),quad (T),
]
with an optional zero appended to the final locked block for width 11. The sum relation gives X=−T−Y. The two parity omissions, using zero-based indices, are [3,4] and [4,5]. The first parity result is the sum of the four indicators for T,Y,T−Y,T+Y, and so it vanishes exactly if T=Y=0. On that subspace the second result is the indicator for Z. Again only the zero signed difference remains. All windows are complements of a singleton or adjacent pair.

## Exceptions and replay scope

For width 5 and width 9 the finite obstruction enumerates every choice of the n−3 distinct arithmetic windows (45 and 18,564 choices, respectively). Group binary tapes by their arithmetic report, and take the nonzero binary XOR supports of every within-fiber pair. Two parity windows would need to read odd on at least one member of the pair of tests for every such support. No pair does. Duplicate arithmetic windows cannot rescue this: they would make a redundant read and contradict the global n−1 lower bound. At width 5 the same check can even allow all proper no-singleton windows (105 arithmetic bank choices), with no solution.

The constructions were checked on 64,960 inputs through width 15. Both obstructions use the full cube; they are not statements about a prescribed subset of routes or actual prime occurrence.

```js
function twoLong(n){
 if(n===5||n===9||n<5)return null;
 const G=[];
 let B;
 if(n===10||n===11){
  G.push([1,2],[2,3],[4],[5,6],[6,7],[7,8],[9]);
  if(n===11)G.push([9,10]);
  B=[[3,4],[4,5]];
 }else{
  const s=n-5;
  let K=1;while(3*K<s)K+=6;
  if(K>s)throw Error("coverage");
  G.push([2,3],[3,4]);let i=5,z=s-K;
  for(let j=0;j<K;j++){
   const t=Math.min(2,z);
   if(t===0)G.push([i]);
   else if(t===1)G.push([i],[i,i+1]);
   else G.push([i+1],[i,i+1],[i+1,i+2]);
   i+=1+t;z-=t;
  }
  B=[[1,2],[2]];
 }
 return {G,B};
}
let z=0;
for(let n=6;n<=15;n++)if(n!==9){
 const {G,B}=twoLong(n),S=new Set();
 for(let x=0;x<1<<n;x++){
  const a=Array.from({length:n},(_,i)=>(x>>i)&1),T=a.reduce((s,v)=>s+v,0);
  const key=G.map(o=>(T-o.reduce((s,i)=>s+a[i],0))%3).join("");
  S.add(key+B.map(o=>(T-o.reduce((s,i)=>s+a[i],0))&1).join(""));z++;
 }
 if(S.size!==1<<n||G.length!==n-3)throw Error("two-long "+n);
}
if(z!==64960)throw Error("count");

function windows(n,minLen=2){const F=(1<<n)-1,m=new Set();for(let i=0;i<n;i++)for(let l=minLen;l<n;l++){let s=0;for(let j=0;j<l;j++)s|=1<<((i+j)%n);m.add(s);}return [...m];}
function find(n,ell,minLen=2,limit=1000000){
 const W=windows(n,minLen),N=1<<n,m=n-1-ell,pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i&(i-1)]+1;
 const f=W.map(w=>Array.from({length:N},(_,i)=>pc[i&w]%3)), F=(1<<n)-1;let found=null,t=0;
 function rec(A,P,st){
  if(found||t>=limit)return;
  if(A.length===m){t++;
   const M=new Map();for(let i=0;i<N;i++){if(!M.has(P[i]))M.set(P[i],[]);M.get(P[i]).push(i);}
   if([...M.values()].some(x=>x.length>1<<ell))return;
   const D=[...new Set([...M.values()].flatMap(x=>x.flatMap((a,i)=>x.slice(i+1).map(b=>a^b))))];
   function pick(B,S,ft){if(found)return;if(!S.length){found=[A.map(i=>W[i]),B.map(i=>W[i]),D];return;}if(B.length===ell)return;for(let i=ft;i<W.length;i++)pick([...B,i],S.filter(x=>!(pc[x&W[i]]&1)),i+1);}
   pick([],D,0);return;
  }
  for(let i=st;i<=W.length-m+A.length;i++){rec([...A,i],P.map((v,j)=>3*v+f[i][j]),i+1);if(found||t>=limit)return;}
 }
 rec([],Array(N).fill(0),0);return {n,ell,t,found};
}
for(const [n,want] of [[5,45],[9,18564]]){
 const q=find(n,2,n-2);
 if(q.found||q.t!==want)throw Error("expected no two-parity long bank at "+n);
}
```
