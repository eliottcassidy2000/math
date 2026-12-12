# A sparse Pascal guard obstruction names the first failed adjacent pair
December 12, 2026. [Riemann's height-five digit machine](riemann_gilbreath_height_five_spike_digit_machine_20261212.md) counts tap sets on dyadic widths, building on [Euler's guarded-spike reduction](https://github.com/eliottcassidy2000/math/commit/74ad372ae8fbf3f865706892a33cb0c05c9ed0ad). Here a different exact observer works at **arbitrary** width: for k given taps, the first failed guard is read from at most k² bitwise unions per carry length. It needs neither the full width-n inverse Pascal row nor the all-input automaton.

## Obliteration by pairs of virtual taps

Use zero-based addresses. For taps A⊆[0,n−1], the inverse Pascal bit is q(j)=Σ_{a∈A} 1_{a⊆j} mod 2, where inclusion means bitwise submask. Partition possible failed pairs (j,j+1) by the number t of trailing ones of j. Put p=2^t, and write

    j=2p u+(p−1),     j+1=2p u+p.

On this carry class the low parts of j and j+1 are prescribed, and their high part u is identical. Throw out left taps whose low bits are not contained in p−1, and right taps whose low bits are not contained in p. Strip those low bits from the remaining left and right lists; keep multiplicities in the lists. The product q(j)q(j+1), as a Boolean function of u, is the mod-two sum of the submask indicators at the pairwise unions of one left and one right stripped tap. This follows from 1_{a⊆u}1_{b⊆u}=1_{(a OR b)⊆u}.

Cancel even multiplicities of the unions. If the list is nonempty, its **least numeric address** v is the first u at which the product is 1: a proper submask is strictly smaller, so no other noncanceling tap can change the bit at v and none can contribute before it. Keep this witness only if 2p v+p≤n−1. Finally minimize 2p v+p−1 over the carry classes that survive. This returns the actual first failed pair, or verifies the guard if none survives. In particular the witness is a union of **two marked tap prefixes**, after the carry bits have been accounted for.

This exact test uses O(k² log n) expected dictionary operations with word-sized addresses (or the corresponding multiprecision cost). One can also implement it with sorted multisets. It applies only to the finite binary guarded-spike model, not to showing that any prime Gilbreath tape reaches such a prefix.

## Height-six census

With threshold H−2=4, the number of transmitting guarded prefixes is **2,199 at width 27**; exactly 1,587 have four taps, in addition to the 612 of height five. At widths 8,16,32,64,128 the totals are respectively 37,335,4,177,57,835,839,773. These are exact finite counts, not an asserted all-depth recurrence.

The replay checks the sparse witness against the literal first failed adjacent pair and an independent packed-bitset guard on all 122,436 supports of size at most four through width 27. The larger census uses the packed inverse columns to avoid materializing individual rows.

```js
function witness(n,A){
 let best=n;
 for(let p=1;p<n;p*=2){
  const low=2*p-1, cap=Math.floor((n-1-p)/(2*p));
  if(cap<0)break;
  const L=A.filter(a=>!(a&(low^(p-1)))).map(a=>Math.floor(a/(2*p)));
  const R=A.filter(a=>!(a&(low^p))).map(a=>Math.floor(a/(2*p)));
  const M=new Set();
  for(const a of L)for(const b of R){const m=a|b;if(M.has(m))M.delete(m);else M.add(m);}
  let u=Infinity;for(const m of M)u=Math.min(u,m);
  if(u<=cap)best=Math.min(best,2*p*u+p-1);
 }
 return best===n?-1:best;
}
function naive(n,A){let prev=0;for(let j=0;j<n;j++){
 let a=0;for(const m of A)a^=Number((m&j)===m);
 if(prev&&a)return j-1;prev=a;
}return -1;}
let comparisons=0;
function count(n,r=4,verify=false){
 const C=Array.from({length:n},(_,a)=>{
  let m=0n;for(let j=0;j<n;j++)if((a&j)===a)m|=1n<<BigInt(j);return m;
 });
 const hist=Array(r+1).fill(0),S=[];
 function rec(i,m){
  const ok=!(m&(m>>1n));if(ok)hist[S.length]++;
  if(verify){const u=witness(n,S),v=naive(n,S);
   if(u!==v||ok!==(u<0))throw Error(JSON.stringify({n,S:S.slice(),u,v}));comparisons++;}
  if(S.length===r)return;
  for(let a=i;a<n;a++){S.push(a);rec(a+1,m^C[a]);S.pop();}
 }
 rec(0,0n);return [n,...hist,hist.reduce((x,y)=>x+y,0)];
}
for(let n=1;n<=27;n++)count(n,4,true);
const table=[8,16,27,32,64,128].map(n=>count(n));
console.log({comparisons,table});
```
