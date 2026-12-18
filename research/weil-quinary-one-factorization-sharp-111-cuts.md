# A one-factorization of K10 covers at most 111 balanced cuts, sharply

Among all one-factorizations of K10, the maximum number of unordered balanced cuts crossed by at least one factor is **111 of 126**. Thus even the best balanced candidate passing the [triple-cut one-factorization necessity](https://github.com/eliottcassidy2000/math/blob/b5292bfd1ee5927ae7386fc89a91b5dfbb2f6c77/research/rainbow-quinary-nine-coordinate-necessary-geometry.md) misses fifteen cuts. This is a sharp statement about factorizations, not about arbitrary families of nine matchings. The [separate shell proof](https://github.com/eliottcassidy2000/math/blob/ccd2bc625aab5dfd58e15d14ec621653cb140804/research/quinary-rainbow-menu-exact-ten-matching-shell-argument.md) handles the mixed unbalanced case and establishes the unrestricted ten-coordinate optimum.

The union of any two distinct factors is an alternating even-cycle cover of ten vertices. Because no edge repeats, its only component-length patterns are 10 and 4+6. By relabeling every factorization is a completion of at least one of the two explicit initial pairs. No isomorphism catalogue is needed. Generate the 945 perfect matchings by pairing the least available vertex with any other. Store each matching's 45-edge mask and its 126-cut mask, representing each cut by its shore not containing vertex 9. At each step pick the factor containing the next unassigned edge incident with vertex 0, and require edge disjointness. Every completion is produced once within its chosen normalization. After all nine factors, the score is the size of the union of the cut masks.

The search has **173,008** completions for the normalized 10-cycle pair and **168,384** for the normalized 4+6 pair. These are labeled completion counts for two fixed pairs, not counts of isomorphism classes or a partition of all labeled factorizations. One attaining factorization is:
```text
[[[0,1],[2,3],[4,5],[6,7],[8,9]],[[0,9],[1,2],[3,4],[5,6],[7,8]],[[0,2],[1,3],[4,6],[5,8],[7,9]],[[0,8],[1,6],[2,4],[3,7],[5,9]],[[0,3],[1,4],[2,9],[5,7],[6,8]],[[0,4],[1,7],[2,5],[3,8],[6,9]],[[0,6],[1,9],[2,7],[3,5],[4,8]],[[0,7],[1,5],[2,8],[3,6],[4,9]],[[0,5],[1,8],[2,6],[3,9],[4,7]]]
```

## Exact replay

```js
function factor(){
const n=10, id=Array.from({length:n},()=>Array(n));let E=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)id[i][j]=id[j][i]=E++;
const cuts=[];for(let x=0;x<512;x++)if(x.toString(2).split("1").length===6)cuts.push(x);
const bin=Array.from({length:n},()=>[]),all=[];
function gen(U,P){if(U){let a=U&-U,rest=U^a;for(let b=rest;b;b&=b-1){let c=b&-b;gen(rest^c,[...P,[31-Math.clz32(a),31-Math.clz32(c)]]);}return;}
let l=0,h=0;
for(const [i,j]of P){const e=id[i][j];if(e<32)l|=1<<e;else h|=1<<(e-32);}
let m=[0,0,0,0];for(let k=0;k<cuts.length;k++){const x=cuts[k];if(P.every(([i,j])=>((x>>i^x>>j)&1)))m[k>>>5]|=1<<(k&31);}
const W={l,h,m,P};all.push(W);bin[P[0][1]].push(W);}
gen((1<<n)-1,[]);
function get(P){const key=JSON.stringify(P.map(x=>[...x].sort((a,b)=>a-b)).sort((a,b)=>a[0]-b[0]));return all.find(x=>JSON.stringify(x.P)===key);}
const base=get([[0,1],[2,3],[4,5],[6,7],[8,9]]);
const next=[get([[1,2],[3,4],[5,6],[7,8],[9,0]]),get([[1,2],[3,0],[5,6],[7,8],[9,4]])];
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;}
let best=0, witness=null,N=[],hist={};
for(const mid of next){
 const Z=[base,mid], by=bin.filter((_,j)=>j>0&&j!==base.P[0][1]&&j!==mid.P[0][1]).map(H=>H.filter(x=>!((x.l&(base.l|mid.l))||(x.h&(base.h|mid.h)))));
 by.sort((a,b)=>a.length-b.length);let count=0;
 function go(j,l,h,u,v,w,x){if(j===by.length){count++;const s=pop(u)+pop(v)+pop(w)+pop(x);hist[s]=(hist[s]??0)+1;if(s>best){best=s;witness=Z.map(z=>z.P);}return;}
 for(const y of by[j])if(!((y.l&l)||(y.h&h))){Z.push(y);go(j+1,l|y.l,h|y.h,u|y.m[0],v|y.m[1],w|y.m[2],x|y.m[3]);Z.pop();}}
 go(0,base.l|mid.l,base.h|mid.h,...base.m.map((x,i)=>x|mid.m[i]));
 N.push(count);
}
return {best,N,hist,witness};
}
const res=factor();
if(res.best!==111||res.N.join()!=="173008,168384")throw Error("factorization maximum");
const E=new Set(res.witness.flat().map(([a,b])=>a+","+b));
if(E.size!==45)throw Error("not a factorization");
let c=0;
for(let x=0;x<512;x++)if(x.toString(2).split("1").length===6&&
 res.witness.some(P=>P.every(([a,b])=>((x>>a)&1)!==((x>>b)&1))))c++;
if(c!==111)throw Error("witness score");

```

The last six lines verify the witness by direct shore membership, independent of the cut-mask union. The two normalizations preserve the matching constraints from the [marked-cut model](https://github.com/eliottcassidy2000/math/blob/8970aa72cd1711f985f1972d7b64c72519b9eb4f/research/rainbow-menu-matching-cut-lower-bound-and-quinary-bracket.md), rather than sampling nominal digit patterns. This is a finite menu calculation, not a prime-phase realization.
