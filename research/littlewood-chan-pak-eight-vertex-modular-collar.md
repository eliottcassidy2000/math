# Eight vertices buy thirteen preserved low bits in the strong collar

[Hadamard's one-arc collar and six-vertex padding](https://github.com/eliottcassidy2000/math/blob/4b8315bb7e39c9b2e6e26e5c5207fb22ae6d457c/research/hadamard-chan-pak-strong-tournament-modular-collar.md) use H(C(T))=h(T)+P2(T). A pad B prepended as an ordered block gives
```
H(C(B→T)) = h(B) h(T) + P2(B) P2(T).
```
The known odd multiplier h(B) is invertible at 2. All contributions and costs below are for the pad alone; the host's own valuation and the collar's two public vertices are separate.

An eight-vertex pad with outgoing row masks **[62,28,56,240,224,194,135,7]** has h(B)=599 and P2(B)=8192. Copies preserve **13 bits per eight vertices** after division by the known odd unit, improving on 8 per six. This pad is strong itself: 0→1→2→3→4→5→6→7→0 is a directed cycle. There are four unlabeled maximizers and all four have the same (h,P2). The order-seven maximum is nine bits (eight classes); the order-eight maximum is thirteen. The census counts every tournament once up to isomorphism.

| order | unlabeled tournaments | maximum v2(P2) | maximizers |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 |
| 2 | 1 | 2 | 1 |
| 3 | 2 | 3 | 1 |
| 4 | 4 | 5 | 1 |
| 5 | 12 | 6 | 2 |
| 6 | 56 | 8 | 2 |
| 7 | 456 | 9 | 8 |
| 8 | 6880 | 13 | 4 |

**Exact packing with blocks of order at most eight.** At total pad size N=8q+r, the maximum is 13q+g(r), where g(0..7)=(0,1,2,3,5,6,8,9). Repeating the eight-block and appending a maximizer for r attains it. For the upper bound, the eight residue values satisfy the 64 elementary inequalities g(a)+g(b)≤13 floor((a+b)/8)+g((a+b) mod 8); the right-hand formula is therefore superadditive and dominates each summand. This is optimal for the specified block menu, not a bound for single blocks above eight vertices.

**Why the odd-unit normalization matters.** A tournament with h=1 must be transitive. Every nontransitive tournament has a directed triangle, and all three Hamilton paths on that triangle extend separately by inserting the remaining vertices one at a time into the existing paths. Insertion preserves the relative order of the triangle, so they stay distinct. A transitive pad on N vertices has P2=2^N. Thus with the stronger requirement h(B)=1 (no change at all to the leading multiplier), this padding rule can never gain more than one bit per vertex.

## Replay

A score-ordered canonical form suffices: sort the vertices by outdegree, then minimize the encoding over all permutations within each degree class. Any isomorphism preserves the degree classes; coincident canonical encodings are the same labeled orientation after reordering. Each next order is complete by deleting one vertex, choosing its predecessor representative, and enumerating every orientation to the reinserted vertex. Subset DP then counts paths independently of the canonical form.

```js
function census(max) {
 let prev=[[0]],report=[];
 const vp=n=>{let k=0;while(!(n&1)){n>>=1;k++;}return k};
 for(let n=1;n<=max;n++){
 const cases=n===1?prev:(()=>{const st=new Map;for(const a of prev)for(let out=0;out<1<<(n-1);out++){const b=a.map((v,i)=>v|((!(out>>i&1))<<(n-1))).concat(out);const groups=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)groups[b[i].toString(2).replaceAll("0","").length].push(i);
 const base=groups.flat(),targets=base.map(i=>groups[b[i].toString(2).replaceAll("0","").length]);let min=Infinity,order=[];const go=(len,used,val)=>{if(len===n){if(val<min)min=val;return}for(const i of targets[len])if(!(used>>i&1)){order[len]=i;let z=0;for(let j=0;j<len;j++)z=(z<<1)|((b[i]>>order[j])&1);go(len+1,used|1<<i,val*2**len+z)}};go(0,0,0);if(!st.has(min))st.set(min,b);}return [...st.values()]})();
 let top=-1, winners=[],dist={};
 for(const b of cases){let N=1<<n,F=N-1,D=new Int32Array(N*n),H=new Int32Array(N);H[0]=1;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
 for(let s=1;s<N;s++)for(let i=0;i<n;i++){const k=D[s*n+i];H[s]+=k;if(k)for(let j=0;j<n;j++)if((b[i]&~s)>>j&1)D[(s|1<<j)*n+j]+=k;}
 let f=0;for(let s=0;s<N;s++)f+=H[s]*H[F^s];const v=vp(f);dist[v]=(dist[v]??0)+1;if(v>top){top=v;winners=[]}if(v===top)winners.push({h:H[F],f,b});
 }
 report.push({n,count:cases.length,top,dist,winners:winners.slice(0,6),num:winners.length});prev=cases;
 }
 return report;
}
console.log(census(8));
```
