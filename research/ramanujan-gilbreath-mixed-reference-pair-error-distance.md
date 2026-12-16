# One wrong paired experiment is correctable in a single-sign Gilbreath reference

The [two-source full-rank theorem](https://github.com/eliottcassidy2000/math/blob/f65a2bda8cbea01afa85cc2fe5fe6d17ea5e4d34/research/gilbreath-arbitrary-single-negative-full-mixed-quotient-two-source.md) gives a tree of earlier masks. A tree, used once per edge, cannot even detect one erasure. But using alternate later witnesses as distinct paired experiments gives more redundancy. At every dyadic P>=16 and every single negative reference (including inert references), **the full menu of two-source paired experiments corrects one wrong paired bit or two erased paired bits**, up to the constant vector on the interior. More generally the minimum cut is at most P/4−1, and is exactly P/4−1 at P=16,32,64 by exact weighted cut replay. Equality at all larger widths is not asserted.

## Measurement model

The unknown is a binary vector on the P−2 interior sources, modulo adding the constant vector. The paired experiment g,h gives the dot product of the earlier two-source mask with this vector, when the later gate is active and the Lucas bridge is odd. Distinct gate pairs are distinct experiments, even if their resulting two-source masks coincide. A simple edge between the two sources then has weight equal to the number of such later witnesses. The response difference between two messages is the edge cut of their disagreement set, with this multiplicity. Thus minimum distance is the weighted minimum cut. This costs separate paired experiments; one error in a reused raw single read could corrupt several pair values and is not the error model here. As in the [shared-edge erasure problem](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cut-codes/shared-edge-erasure-two-batch-exact-bmatching.md), one must retain what the instrument physically returns: here the response is XOR and not a vertex-incidence flag.

## Endpoint and seam witness counts

There is only one possible earlier pair touching position 1, from g=(1,1) with mask {1,2}. Its possible later gates are (w,1) at the odd heights 3,5,...,P−3. Their unsigned activation alternates, starting off at 3; the ones at 5 mod 4 are active. A single live reference can reverse an initial segment, and nothing else: for a reference (v,j), only j=0 or 1 can affect these gates, and since w is odd the low-bit Lucas test is constant along the entire list w<v. Reversing an initial segment of this alternating list cannot decrease its count. There are P/4−1 unsigned active heights. The reflected upper endpoint has the same guarantee. Taking the positive reference achieves degree exactly P/4−1 at an endpoint. For an arbitrary reference the two endpoint gates cannot both change multiplicity: one would require j<=1, the other its reflection <=1, forcing v>=P−3. At v=P−3 the reflected and original column cannot both be 0 or 1 except j=1, but v=P−3 is odd and then j&v!=0. At v=P−2 the positions j=0,1 would be reflections, but the initial segment is now the entire even-length list, so its reversal preserves its count. At v=P−1 the apex sign changes neither count: its column is 0, and the odd height difference cannot contain the required low bit for k=1. Hence at least one endpoint has degree exactly P/4−1 in all cases.

For the interior seam {3,4}, take g=(1,3) and later h=(w,k) for k=2,3 and w=2,6,...,P−6. Both families are bridged: w−1 is odd. The unsigned valuation at either k is v₂(P−2−w)−1, so activation alternates starting on at w=2. For each fixed k, a live reference can only reverse an initial segment, because the Lucas test uses k−j in 0,1,2,3 and w has fixed residue mod 4. Such a reversal loses at most one active witness out of the P/8 originally active ones in each family. Thus the seam has at least P/4−2 witnesses, at least six for P>=32.

## All-width bound and replay

At P=16 exact weighted elimination of cuts (Stoer–Wagner contraction) gives distance 3 for all 81 live choices, including the inert baseline represented by v=0. At P>=32 both parity lifts preserve distinct gate pairs and inherit distance at least 3 on the two smaller interior sets, by the parity case split in the linked full-rank proof. Add the seams {1,2},{3,4},{P−3,P−2}; each has at least 3 parallel experiments. Any nontrivial cut either cuts one of the two internal blocks or crosses one of these seams between blocks or exterior interior points. Induction gives the claim. At width 8, the simple earlier-pair restriction is disconnected in two references, and the remaining reference graphs have distance 1.

```js
function edgeGraph(P,v,j){const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k;};const act=[],N=P-2,A=Array.from({length:N},()=>Array(N).fill(0));
if(v&j)v=0;
for(let w=2;w<P-1;w++)for(let k=1;k<P-1-w;k++){const n=P-1-w,c=pc(k)+pc(n-k)-pc(n),x=k-j,y=v-w; if(c&&((c===1)!==(y>0&&x>=0&&(x&y)===x)))act.push([w,k]);}
for(let u=1;u<P;u*=2)for(let i=u;i<P-1-u;i++)if(u&i){let n=0;for(const [w,k]of act){const d=i-k;if(w>u&&d>=0&&(d&(w-u))===d)n++;} A[i-1][i+u-1]=A[i+u-1][i-1]=n;}
return A;}
function cut(A){const N=A.length,V=Array.from({length:N},(_,i)=>i);let best=Infinity;while(V.length>1){const used=new Set(),w=Array(N).fill(0);let last;for(let z=0;z<V.length;z++){let n;for(const i of V)if(!used.has(i)&&(n===undefined||w[i]>w[n]))n=i;used.add(n);if(z===V.length-1){best=Math.min(best,w[n]);for(const i of V)if(i!==last&&i!==n)A[last][i]=A[i][last]+=A[n][i];V.splice(V.indexOf(n),1);break;}for(const i of V)if(!used.has(i))w[i]+=A[n][i];last=n;}}return best;}
for(const P of [8,16,32,64]){
 let histogram={};
 for(let v=0;v<P;v++)for(let j=0;j<P-v;j++)if(!(v&j)){
  const d=cut(edgeGraph(P,v,j));histogram[d]=(histogram[d]??0)+1;
 }
 if(P===8?histogram[0]!==2||histogram[1]!==25:histogram[P/4-1]!==3**Math.log2(P))throw Error("cut replay");
 console.log(P,histogram);
}
```

This is a result about paired experiments in a frozen one-sign reference, not about realizing their edits on primes, or about references with arbitrarily many negative signs.
