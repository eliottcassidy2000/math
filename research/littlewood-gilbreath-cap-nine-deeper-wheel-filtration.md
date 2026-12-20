# Which wheel primes stop the deeper positive cap-nine runs?

In the [previous exact cap-nine census](https://github.com/eliottcassidy2000/math/blob/0d9f54c4597b615d809e093a03ce261601b8311f/research/littlewood-gilbreath-positive-three-runs-deep-capped.md) the all-prime-admissible positive mod-three run ceilings at depths 4 and 5 were 35 and 28. The full wheel through 31 is unnecessary. Here a cell must be 3 or 6 (zeros excluded), and all raw half-gaps are between 1 and 9.

| Prime tests | Depth 4 maximum | Depth 5 maximum |
|---|---:|---:|
| 3,5,7 | Unbounded wheel walk | Unbounded wheel walk |
| Through 11 | 40 | 58 |
| Through 13 | 35 | 30 |
| Through 17 | 35 | 28 |

In particular the depth-four bound holds for actual starts above **13**, and depth five for starts above **17**. These are upper bounds on actual primes; attaining runs at those depths are still known only as admissible patterns.

At depth four the 40-cell wheel winners at 11 are a reversal pair with 34 threes and six sixes, span 442. Both cover all residues at 13. At the new length 35, there are four oriented words after 13; two each contain one six and cover every residue mod 19, leaving the two all-three words at span 396. Thus 19 does not lower the length bound; it distinguishes which maximum words are genuinely admissible.

At depth five the 58-cell winner at 11 has **every raw half-gap divisible by 3**, and its output has 52 threes and six sixes over span 774. It covers the residue field at 13. The unique 30-cell winner after 13 uses nonconstant raw residues instead, and 17 kills it. At the final ceiling 28 all four all-prime-admissible oriented winners lie back on the constant raw residue rail, each with 25 threes and three sixes over span 396. So the optimal **carrier itself changes twice** as the wheel grows. Merely optimizing the constant-residue subfamily at every wheel would miss the intermediate 30.

## Two finite checks

For recurrence, use a graph state consisting of the last d named half-gaps and the latest prime residue. Its last d+1 input prime residues must all be units in the wheel. Append g if the new depth-d cell is 3 or 6 and the new site is still a unit; retain the last d gaps. Every edge accounts for one more output cell. A directed cycle therefore permits unbounded modular walks, but makes no actual-prime claim. Acyclic cases have a finite longest walk, computed by topological deletion, starting from any admissible state. This generalizes the [depth-three seam check](https://github.com/eliottcassidy2000/math/blob/4813af6053d1e300f4bc05b2412471d3cd17de6b/research/shannon-gilbreath-cap-nine-prime-eleven-mandatory-seams.md).

```js
function wheel(H,d,W,mode){
 const S=H**d, base=H**(d-1), size=S*W, X=Array.from({length:S},()=>[]), back=Array.from({length:S},()=>[]);
 function fold(a){for(let i=0;i<d;i++)a=a.slice(1).map((x,j)=>Math.abs(x-a[j]));return a[0];}
 for(let i=0;i<S;i++){let a=[],t=i;for(let k=0;k<d;k++){a.unshift(t%H+1);t=Math.floor(t/H);}
 const alive=Array.from({length:H},(_,k)=>k+1).filter(g=>{const y=fold([...a,g]);return y>0&&(mode?y===mode:y%3===0);});back[i].push(0);for(let k=d-1;k>=0;k--)back[i].push(back[i].at(-1)+2*a[k]);
 X[i]=alive.map(g=>[(i%base)*H+g-1,2*g]);}
 const good=new Uint8Array(W),res=[];for(let r=0;r<W;r++){let gcd=(a,b)=>b?gcd(b,a%b):a;if(gcd(r,W)===1){good[r]=1;res.push(r);}}
 const D=new Uint8Array(size),U=new Uint16Array(size),V=new Uint8Array(size);let nodes=0,edges=0;
 for(let i=0;i<S;i++)if(X[i].length)for(const r of res){if(!back[i].every(t=>good[(W+r-t%W)%W]))continue;const a=i*W+r;if(!V[a]){V[a]=1;nodes++;}
 for(const [j,g] of X[i]){const s=(r+g)%W;if(!good[s])continue;const b=j*W+s;if(!V[b]){V[b]=1;nodes++;}D[b]++;edges++;}}
 const Q=new Uint32Array(nodes);let l=0,rr=0,mx=0;
 for(let j=0;j<size;j++)if(V[j]&&D[j]===0)Q[rr++]=j;
 while(l<rr){const a=Q[l++],i=Math.floor(a/W),r=a%W;for(const [j,g] of X[i]){const s=(r+g)%W;if(!good[s])continue;const b=j*W+s;if(U[b]<U[a]+1)U[b]=U[a]+1;if(U[b]>mx)mx=U[b];if(--D[b]===0)Q[rr++]=b;}}
 return {H,d,W,mode,nodes,edges,cyclic:l!==nodes,left:nodes-l,max:l===nodes?mx:null};
}
for(const d of [4,5]){
 const a=wheel(9,d,105,0), b=wheel(9,d,1155,0);
 if(!a.cyclic||b.cyclic||b.max!==(d===4?40:58))throw Error("graph");
}
```

For the length and terminal words, the second replay instead retains a mask of allowed initial residues separately at each prime. This avoids expanding a large product graph when adding 13 and 17. Two identical numeric prefixes have the same masks, and every printed longest word is directly re-folded and checked against the remaining primes. The depth-four loop ends at 13; the depth-five loop ends at 17.

```js
function run(H,d,P,mode){
 const a=[],R=P.map(p=>2**p-2),F=[], W=[];let n=0,deep=0,stop=false;
 function rec(off,M){const l=a.length;if(l>d){let j=l-d;if(j>deep){deep=j;W.length=0;}if(j===deep&&W.length<100)W.push(a.map(z=>z[0]));F[j]=(F[j]??0)+1;}
 if(++n>5000000||l>190){stop=true;return;}
 for(let g=1;g<=H;g++){const x=[g];for(let j=0;j<d&&j<l;j++)x.push(Math.abs(x[j]-a[l-1][j]));if(l>=d&&(!x[d]||(mode?x[d]!==mode:x[d]%3)))continue;
 const y=off+2*g,L=M.map((m,k)=>m&~(1<<((P[k]-y%P[k])%P[k])));if(!L.every(Boolean))continue;
 a.push(x);rec(y,L);a.pop();if(stop)return;}}
 rec(0,R);return {d,P,n,deep,W,count:F[deep],stop};}
for(const [d,last,m,n] of [[4,11,40,2],[4,13,35,4],[5,11,58,1],[5,13,30,1],[5,17,28,4]]){
 const P=[3,5,7,11,13,17].filter(p=>p<=last), r=run(9,d,P,0);
 if(r.stop||r.deep!==m||r.count!==n)throw Error("prefix");
 for(const w of r.W){
  const A=[0];for(const g of w)A.push(A.at(-1)+2*g);
  const excluded=[];for(let p=3;p<=A.length;p+=2){let prime=true;for(let s=2;s*s<=p;s++)if(p%s===0)prime=false;if(prime&&new Set(A.map(t=>t%p)).size===p)excluded.push(p);}
  let b=w;for(let k=0;k<d;k++)b=b.slice(1).map((t,i)=>Math.abs(t-b[i]));
  console.log(d,last,w,A.at(-1),b,excluded);
 }
}
```
