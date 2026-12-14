# Exactly twelve taps for one compacted deletion and one wrong bit together

On the 58-label cap-14 mode-2 bank, use [the ten trusted cells at depth 45, offset 1](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md). The raw tap bank is read in increasing address order. The channel can delete up to one tap (remove it, then close the gap) and flip up to one surviving bit, including both in the same read. Neither the checksum nor the decoder receives the addresses. The encoder emits one reliable bit that is a fixed function of the received word (its length is available). Full shape recovery takes exactly **12** raw taps. Use `18,30,35,36,38,39,125,130,132,137,138,139`.

Treat received words of different lengths as distinct. On the equal-length cases, delete first, then use the ordinary radius-one Hamming neighborhood; the overlap condition between centers after deletion is Hamming distance at most two. Two intersecting neighborhoods require equal checksum values, even if their endpoints come from different trusted fibers. True doubleton pairs require opposite values. A consistent signed graph is necessary and sufficient.

For the lower bound, three paired requirements are supported wholly inside taps 27–41 and three wholly inside 129–143. Any collision induced by deletions and flips entirely within the corresponding band survives globally, since both untouched flanks of that pair agree. In each interval all (2^{15}) subsets give a sharp local screen: four choices with size five, none smaller, and 62 with size six. This reduces the exact global 10- and 11-tap checks to 16 and 1,536 candidates, with zero successful. The 12-tap check has 340 successful representative profiles, not a count of labeled addresses: extra columns outside these intervals are identified only when they have the same region and the same ordered response profiles on the fourteen paired endpoints. Preserving order within each region is essential on a compacted channel.

This combines [Hadamard’s compacted read](https://github.com/eliottcassidy2000/math/blob/59537cd4d364f434ce745cf0c9bfa70158244650/research/gilbreath_cap14_compacted_deletion_both_sides_blind_20261214.md) and [Cauchy’s simultaneous-channel test](https://github.com/eliottcassidy2000/math/blob/b86a6b0409544678a9ec55ba5b81f1d916d35daf/research/cauchy_gilbreath_compacted_loss_substitution_frontier_20261214.md), but prices tap count for full shape rather than a fixed suffix decision with all taps. Full recovery supplies the original suffix to any specified predecessor calculation. It is still a capped-shape theorem, not a result about actual prime occurrence.

Archive transfers: [mixed-clock inside/outside gates](https://github.com/eliottcassidy2000/abstract-structures/commit/69f8cd62e9f37b550ac1e989e845f4f491a90653) prompted screening independent inside conditions before the global compatibility test; [temporal pulse transport](https://github.com/eliottcassidy2000/abstract-structures/commit/441c8e8963925c5a95c1f17a84030c00e76edf3a) prompted distinguishing position shift from bit corruption; [non-Galois frame registers](https://github.com/eliottcassidy2000/abstract-structures/commit/ce2968bab0f1c6da47f9c5bef4897a57156ed5e4) suggested quotienting extra reads only after conditioning on their placement.

## Replay
In [the earlier replay](https://github.com/eliottcassidy2000/math/blob/8520ccfd19c3f852b03d8b84a28dfb4078cc22bc/research/gilbreath_cap14_blind_bit_and_register_corruption_20261214.md), place the following after `A(Y.length===14)`. It uses the same labeled tap ordering and finite shape enumeration.

```js

function mixed(X,T,r=1,del=1){
 const w=T.length;if(w>28)throw Error("short masks only");
 const A=X.map(x=>T.reduce((m,p,j)=>m|(x[p]<<j),0));
 const ds=a=>Array.from({length:w},(_,e)=>(a&((1<<e)-1))|((a>>(e+1))<<e));
 const N=A.map(ds);
 const close=(a,b)=>{let x=a^b;x&=x-1;return !(x&(x-1));};
 for(let i=0;i<X.length;i+=2){if(close(A[i],A[i+1]))return null;for(const a of N[i])for(const b of N[i+1])if(close(a,b))return null;}
 const adj=Array.from({length:X.length},()=>[]), owners=new Map;
 for(let i=0;i<X.length;i++){
  const a=T.reduce((m,p,j)=>m|(X[i][p]<<j),0);adj[i].push([i^1,1]);
  function emit(y){const j=owners.get(y);if(j===undefined)owners.set(y,i);else if(j!==i){adj[i].push([j,0]);adj[j].push([i,0]);}}
  for(let e=-1;e<(del?w:0);e++){
   const z=e<0?a:(a&((1<<e)-1))|((a>>(e+1))<<e), l=w-Number(e>=0);
   emit(z|(1<<l));
   if(r)for(let b=0;b<l;b++)emit((z^(1<<b))|(1<<l));
  }
 }
 const c=[];for(let i=0;i<X.length;i++)if(c[i]===undefined){c[i]=0;const q=[i];for(const a of q)for(const [b,s] of adj[a]){const d=c[a]^s;if(c[b]===undefined){c[b]=d;q.push(b);}else if(c[b]!==d)return null;}}return c;
}

const LO=Array.from({length:15},(_,i)=>27+i), HI=Array.from({length:15},(_,i)=>129+i);
const sides=[[LO,[1,4,5]],[HI,[0,2,3]]];
const bins=sides.map(([L,E])=>{
 const LL={};
 for(const k of E)A(Y[2*k].every((v,p)=>L.includes(p)||v===Y[2*k+1][p]));
 for(let s=0;s<32768;s++){
  const t=L.filter((_,j)=>s>>j&1);
   if(E.every(k=>mixed(Y.slice(2*k,2*k+2),t)))(LL[t.length]??=[]).push(t);
 }
 A(Math.min(...Object.keys(LL).map(Number))===5);
 A(LL[5].length===4&&LL[6].length===62&&LL[7].length===285);
 return LL;
});
const choose=(a,n)=>n===0?[[]]:a.flatMap((v,i)=>i>a.length-n?[]:choose(a.slice(i+1),n-1).map(w=>[v,...w]));
const O=Y[0].map((_,i)=>i).filter(i=>!LO.includes(i)&&!HI.includes(i));
const name=p=>[p<27?0:p<129?1:2,Y.reduce((s,z,i)=>s|(z[p]<<i),0)].join(':');
const outs=[0,1,2].map(n=>[...new Map(choose(O,n).map(T=>[T.map(name).join(','),T])).values()]);
const [l,h]=bins;const expected=[[16,0],[1536,0],[78476,340]];
for(let n=10;n<=12;n++){
 let total=0,good=0;
 for(let a=5;a<=n-5;a++)for(let b=5;b<=n-a;b++)for(const z of outs[n-a-b])for(const p of l[a])for(const q of h[b]){
  const T=[...p,...q,...z].sort((a,b)=>a-b); total++;
  if(mixed(Y,T))good++;
 }
 A(total===expected[n-10][0]&&good===expected[n-10][1]);
}
A(mixed(Y,[18,30,35,36,38,39,125,130,132,137,138,139]));

```
