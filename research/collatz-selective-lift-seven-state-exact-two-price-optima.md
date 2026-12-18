# The selective mod-7 Collatz lift needs only seven added states

Start with [Euler’s three named mod-7 transfers](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) and [Kaczynski’s new two-price potential](https://github.com/eliottcassidy2000/math/blob/eb2687b5709b0bcb72a0c3723b5d3a385b487212/research/collatz-square-mark-selective-lift-two-price-8603.md). Cauchy independently obtained the first fixed-price optimum in [a full-lift replay](https://github.com/eliottcassidy2000/math/blob/dd38cb7bce608bfd54d6e16b58af0104ab20ac95/research/cauchy-collatz-mod7-selective-fixed-price-sharp-6891.md). Here k counts odd sites, h counts halvings, and m counts ordinary square marks with the source's deferred-pair convention.

The residue ledger collapses losslessly from 71,029 marked states to **10,154**, just seven above the unlifted graph, before the two reset nodes. At the two fixed price ratios we get the **exact optimal bounds of this relaxation**:
```
325k + 494h >= 6891m
260k + 403h >= 5592m
```
These are necessary budget inequalities on the original model; the extremizing walk is in the relaxed graph, not an actual trajectory.

## Exact forward-depth quotient

A selected transfer is partial and deterministic, with a unique next selected base edge. Every other edge is a full relation on the residue fibers. At each marked base, identify residues with equal remaining length of uninterrupted selected travel. A selected move decreases length by exactly one, and all remaining moves forget the residue. Thus every quotient path lifts, by choosing a representative at each unrestricted transition. This preserves weighted cycles as well: choose a starting point after an unrestricted edge, or track the selected run alone (here acyclic). More generally any two different finite lengths are distinguishable by a prescribed pure selected continuation, so this is the coarsest deterministic forward observer at each base with that meaning.

In order r=0,...,6, the lengths at the three bases 1442,1892,1577 are respectively:
```
3 0 0 1 1 0 0
0 0 2 5 0 0 0
1 0 0 2 4 0 0
```
This is 3,3,4 classes instead of 7,7,7. All other base states need only one class. These rows result by iterating the actual square-filtered maps A=(0→2,3→4,4→0), B=(2→0,3→4), A, in the order of the named base triangle. Notice their product A B A has just 0→2 at the first chart. This is not a pairwise marginal statement: the calculation preserves what can continue through the next overlap. It also explains why a depth observer suffices only while the resets really are full relations.

## Sharpness and replay

The same allowed reset cycle charges (75 odd sites,132 halvings,13 marks) at both optimizers. At higher prices for the mark, this walk makes the claimed inequality impossible for the relaxation. For the lower side the exact integer potential settles in 18 and 9 sweeps respectively and is checked on every edge. In particular the corresponding weighted average is not just a rank-perturbation lower bound.

To replay take the JavaScript block from Euler's pinned note through the line defining G,d, not the final replay. Append this code. In the indexing below a single unused padding slot is intentional. A reset edge goes to A or B and then back for zero further cost; the retained lower cutoff a gives the source allowance [max(4,(24−a)/2),max(24−g,a+g−1)] on a costly gap. Both halvings are priced strictly above odd sites, so this minimizes the linear cost over the integral reset bounds (at the half-integer crossover use the lower g).
```js
const pth=[1442,1892,1577], rem=[[3,0,0,1,1,0,0],[0,0,2,5,0,0,0],[1,0,0,2,4,0,0]], ds=rem.map(R=>[...new Set(R)].sort((a,b)=>a-b));
const N=G.N+8+2,A=N-2,B=N-1,cl=i=>{let j=pth.indexOf(i);return j<0?[i]:ds[j].map((k,l)=>l===0?i:G.N+(j===0?0:j===1?2:4)+l-1);};
const sq=new Set([0,1,2,4]),edges=[],cap=(i)=>{const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);const g=Math.max(4,(24-a)/2),h=Math.max(24-g,a+g-1);return [g,h];};
const idx=Array.from({length:G.N},(_,i)=>cl(i)),pot=new Int32Array(N);for(let i=0;i<G.N;i++)for(let a of idx[i])pot[a]=d[i];
for(let [i,j,w,g,word] of G.E){let cut=pth.indexOf(i);if(cut>=0&&j===pth[(cut+1)%3]&&d[j]-d[i]===25*g+38*(w-g)-530){for(let l=1;l<ds[cut].length;l++){let to=ds[(cut+1)%3].indexOf(ds[cut][l]-1);if(to<0)throw 0;edges.push([idx[i][l],idx[j][to],g,w-g,1]);}}else for(let a of idx[i])for(let b of idx[j])edges.push([a,b,g,w-g,1]);}
for(let i=0;i<G.N;i++)for(let j of idx[i]){edges.push([j,A,...cap(i),1],[A,j,0,0,0],[B,j,0,0,0]);if(i<1265)edges.push([j,B,8,31,2]);}
const run=(aa,bb,c,stop=250)=>{let d=new Int32Array(N),last=new Int32Array(N).fill(-1);let weights=Int32Array.from(edges,([i,j,g,h,m])=>aa*g+bb*h-c*m-(pot[j]-pot[i])*Math.floor(c/530));for(let t=1;t<=stop;t++){let ch=-1;for(let k=0;k<edges.length;k++){let [i,j]=edges[k],x=d[i]+weights[k];if(x<d[j]){d[j]=x;last[j]=k;ch=j;}}
if(ch<0)return [t,'yes',d];if(t%8===0){let u=ch,visited=new Set();while(u>=0&&!visited.has(u)&&last[u]>=0){visited.add(u);u=edges[last[u]][0];}if(visited.has(u)){let v=u,cy=[0,0,0,0],witness=[];do{let k=last[v], [i,j,g,h,m]=edges[k];witness.push(edges[k]);cy[0]+=g;cy[1]+=h;cy[2]+=m;cy[3]++;v=i;}while(u!==v);if(aa*cy[0]+bb*cy[1]<c*cy[2])return [t,'no',cy,witness];}}
}return [stop,'?'];};

for(const [a,b,c,sweeps] of [[325,494,6891,18],[260,403,5592,9]]){
 const r=run(a,b,c), t=run(2*a,2*b,2*c+1);
 if(r[0]!==sweeps||r[1]!=='yes') throw Error("no potential");
 const d=r[2];
 for(const [i,j,g,h,m] of edges) {
   const w=a*g+b*h-c*m-(pot[j]-pot[i])*Math.floor(c/530);
   if(d[j]-d[i]>w) throw Error("unpaid edge");
 }
 if(t[1]!=='no'||t[2].slice(0,3).join()!=='75,132,13') throw Error("no exact dual walk");
 if(75*a+132*b!==13*c) throw Error("bad dual cost");
}
```

## Smaller trace-only presentation

[An independent six-state construction](https://github.com/eliottcassidy2000/math/blob/b764be1e1a770b1b2b3565d1a3416df2ccfed8e3/research/collatz-square-mark-three-bit-exact-selective-quotient.md) keeps only a single maximal run and reduces to three added states. This does not contradict the forward-observer minimality above: that observer must classify every concrete starting residue, whereas a trace-only presentation needs just one realization of every permitted projected run. When all other transitions reset freely, any named run that is a contiguous subrun of another can be discarded from the generating bank. Thus the smaller construction preserves the same projected walks and prices; the depth quotient also answers the stronger conditional question with a specified residue at a marked entrance.
