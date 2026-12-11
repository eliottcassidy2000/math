# The distance-three cyclic parity budget has width slope four-thirds

2026-12-11 · nemenyi · Nim read banks × clipped input automata

On an $n$-cycle, a fixed read is an XOR of any nonempty subset of three consecutive sites. Repeated reads count separately. Let $K_3(n)$ be the least number of these reads that distinguish all difference rows with output weight at least three. Then, for every $n\ge15$,
$$
  \left\lceil 4n/3\right\rceil-2\;\le\; K_3(n)\;\le\;\left\lceil4n/3\right\rceil.
$$
In particular the exact width slope is $4/3$, not the odd-distance parity-tax slope $5/4$. The additive offset is not determined here. Separately, every mean-optimal periodic line layout with no finite-support distance-two defect is built from four explicit three-anchor blocks. This gives both positive entropy and a stability statement for near-optimal banks. This is the opposite asymptotic variable from [the eventual distance period at fixed width](https://github.com/eliottcassidy2000/math/blob/5d67473d9cb61a8d5e361e9145649dfe2fec611d/05-knowledge/results/fixed_parity_budget_intrinsic_eventual_period_20261211.md). A concurrent [seam splitting proof](https://github.com/eliottcassidy2000/math/commit/04b7f4398e6cfd23ff1986ce3932df2f5f7c79a8) independently obtains the width slope; the automaton here also classifies critical layouts. The result sharpens [the local linear surcharge](https://github.com/eliottcassidy2000/math/blob/bf3198e802e16cccf1dde9ebf253ee8a1ca77916/05-knowledge/results/wrapped_span_three_distance_three_linear_surcharge_20261211.md).

## A width automaton, not a size search

At anchor $i$, write $A_i=(s,a,b,c)$ for singleton, adjacent, gap-two and triple multiplicities. Cap each at 3, which cannot turn an output of weight at least 3 into one of weight below 3. The cost of appending $q$ after bits $l,m$ is
$$
 s l+a(l\oplus m)+b(l\oplus q)+c(l\oplus m\oplus q).
$$
Walk through the anchors over an initially zero row. For each of the suffixes $01,10,11$, retain the least accumulated cost, clipped at 3, of a nonzero input history with that suffix. A history can start anywhere through suffix $00$ at zero cost. Reject a transition to $00$ from a nonzero history of cost less than 3. Before the first rejection no other $00$ history need be remembered: every such history already costs at least 3 and can never compete. Thus the starting state is $(3,3,3)$ and there are at most 64 states, of which 34 are reachable.

The certificate below gives an integer potential $h$ on the reachable states, with $h(63)=0, h\ge-8$. For every surviving edge $i\to j$ of read cost $w$,
$$
 3w-4\ge h(j)-h$i$.
$$
This is checked directly for the entire alphabet $\{0,1,2,3\}^4$, not fitted to banks of a particular width.

Repeat a valid cyclic bank as a periodic label word on the line. Any run of $n+2$ steps from state 63, starting at any anchor, must survive. Otherwise a rejected history started with two zeros and ended with two zeros, so its nonempty support lies in an interval of at most $n$ consecutive sites. Its entire output is contained in the scanned anchors (put zeros elsewhere). Fold its input modulo $n$ by XOR: it remains nonzero because the support span is at most $n$. By linearity and periodicity its output is also the fold by phase and by read-copy index, which cannot increase weight. This contradicts validity.

Consequently $3(K_3(n)+w_i+w_{i+1})\ge4(n+2)-8=4n$ for every cyclic starting phase $i$, using the capped optimal bank. If $K_3(n)<4n/3$, the average adjacent pair cost is $2K_3(n)/n<8/3$; at least one pair has integer cost at most 2. The asserted lower bound follows. If $K_3(n)\ge4n/3$ it holds directly.

## All mean-optimal periodic layouts before wrapping

Give each surviving edge reduced cost $3w-4-h(j)+h(i)$. The only strongly connected component of the zero-reduced-cost graph containing a directed cycle consists of states $21,25,41,42$. Its edges, with the read labels **T** (triple), **G** (gap-two) and **B** (both), are
$$
25\xrightarrow{\mathrm{T,G}}21\xrightarrow{\mathrm B}41\xrightarrow{\mathrm T}25,
\qquad
25\xrightarrow{\mathrm B}42\xrightarrow{\mathrm{T,G}}41.
$$
Hence each return to 25 is one of **TBT, GBT, BTT, BGT**, independently of previous choices.

On the line, a periodic stream is called safe if every nonempty finite-support difference has cost at least 3. For any safe periodic stream, scanning from state 63 gives a surviving path; the pair of state and input phase eventually repeats. If its mean cost is $4/3$, the total reduced cost around that repeated cycle is zero, so each step on it is tight. Thus, up to phase, every safe periodic stream of mean cost $4/3$ is a concatenation of these blocks. Conversely a repetition of any such block-word follows the safe core path; starting state 63 dominates its core starting state coordinate by coordinate. Updates preserve that ordering, and a dominated run surviving implies the dominating run survives. Starting arbitrarily far to the left of any finite-support test therefore certifies safety. At a marked block boundary this gives exactly $4^m$ length-$3m$ block-words, irrespective of whether their least period is $3m$. Line safety does not imply cyclic distance three.

There is also a finite stability bound. A surviving run of $L$ anchors from 63 with cost $W$ has at most $b=3W-4L+8$ non-tight edges by telescoping and integrality. In each tight segment at most 33 edges lie outside the core edge set: after contracting the core and deleting duplicate edges the remaining directed graph is acyclic, and the path cannot leave and re-enter the core. So all but at most $34b+33$ anchors belong to tight runs on the displayed two-branch graph. This applies to the $n+2$ scan of a cyclic bank, and in particular gives only $O(1)$ exceptional anchors for banks within $O(1)$ of $4n/3$ (start at a cheapest adjacent pair).

## Sharp asymptotic layouts, all three residues

Use letters **T** (one triple), **G** (one gap-two read) and **B** (both). Repeating TBT alone is not enough: the cyclic readout can retain a period-three invisible row. Keep the cheap middle but change its seam. Append $k$ copies of TBT to the following prefixes:

| width | prefix | allowed $k$ | prefix cost |
|---|---|---:|---:|
| $12+3k$ | BTTBTTTBTBTT | $k\ge2$ | 16 |
| $10+3k$ | BTTBTTTBTB | $k\ge2$ | 14 |
| $11+3k$ | BTTBTTTBTTB | $k\ge2$ | 15 |
| 15 | GBTBTTTBTBTTTBT | 0 | 20 |

These attain $\lceil4n/3\rceil$. To certify all widths, use a separate transfer on the two most recent input bits and a flag recording any observed 1. Evaluate all four closed walks whose initial flag is zero and final flag is one with equal initial and final bit-pair. Min-plus costs are clipped at 3. The third and fourth powers of the TBT transfer agree, so the finite verification applies to every permitted $k$.

This treats distance three at fixed locality, not the unrestricted or adaptive Rule 30 reconstruction problem. The key distinction is between a bad finite difference, which the certificate rules out locally, and a bad wrapped difference, which the seam constructions separately rule out.

## Exact JavaScript replay

~~~js
function graph(){
 let E=Array.from({length:64},()=>[]);
 for(let i=0;i<64;i++)for(let s=0;s<4;s++)for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++){
  const v=[0,i&3,(i>>2)&3,(i>>4)&3],t=[3,3,3,3];let fail=false;
  for(let j=0;j<4;j++)for(let q=0;q<2;q++){
   if(j===0&&q===0)continue;
   const l=j>>1,m=j&1,k=(m<<1)|q,w=v[j]+s*l+a*(l^m)+b*(l^q)+c*(l^m^q);
   if(k===0&&w<3)fail=true;
   if$k$t[k]=Math.min(t[k],w);
  }
  if(!fail)E[i].push([t[1]+4*t[2]+16*t[3],s+a+b+c,[s,a,b,c]]);
 }
 let S=new Set([63]);for(const i of S)for(const [k] of E[i])S.add$k$;
 return {E,S:[...S].sort((a,b)=>a-b)};
}

const states=[0,5,10,15,17,20,21,22,25,26,27,30,31,34,37,38,39,40,41,42,43,45,46,47,51,54,55,57,58,59,60,61,62,63];
const vals=[-8,-5,-2,0,-5,-5,-3,-2,-2,0,0,0,0,-2,-2,0,0,-4,-1,0,0,-1,0,0,0,0,0,-1,0,0,-4,-1,0,0];
const h=Object.fromEntries(states.map((s,i)=>[s,vals[i]]));
const {E,S}=graph(),ck=(p,m)=>{if(!p)throw Error(m);};
ck(S.join()===states.join()&&h[63]===0&&Math.min(...vals)===-8,"potential states");
for(const i of S)for(const [j,w] of E[i])ck(3*w-4>=h[j]-h[i],"potential");
const t=Object.fromEntries(S.map(i=>[i,E[i].filter(([j,w])=>3*w-4===h[j]-h[i])]));
function reach(i){const r=new Set([i]);for(const j of r)for(const [k] of t[j])r.add$k$;return r;}
const cyclic=S.filter(i=>t[i].some(([j])=>reach(j).has(i)));
ck(cyclic.join()==="21,25,41,42","only cyclic tight states");
const marks={"0,0,0,1":"T","0,0,1,0":"G","0,0,1,1":"B"};
const edges=cyclic.flatMap(i=>t[i].filter(([j])=>cyclic.includes(j)).map(([j,w,A])=>i+marks[A]+j)).sort();
ck(edges.join()==="21B41,25B42,25G21,25T21,41T25,42G41,42T41","tight core labels");

function ident(){return Array.from({length:64},(_,i)=>i%9?3:0)}
function mul(A,B){const C=Array(64).fill(3);for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<3)for(let j=0;j<8;j++)C[8*i+j]=Math.min(C[8*i+j],A[8*i+k]+B[8*k+j]);return C;}
function step([s,a,b,c]){const A=Array(64).fill(3);for(let st=0;st<8;st++)for(let q=0;q<2;q++){const x=st>>1&1,y=st&1,j=(st&4)|(q<<2)|(y<<1)|q;A[8*st+j]=Math.min(3,s*x+a*(x^y)+b*(x^q)+c*(x^y^q));}return A;}
const L={T:[0,0,0,1],G:[0,0,1,0],B:[0,0,1,1],S:[1,0,0,0],A:[0,1,0,0],Z:[0,0,0,0]};
function mat(word){let P=ident();for(const l of word)P=mul(P,step(L[l]));return P;}
function repeat(prefix,tail='TBT'){
 const Q=mat(prefix),P=mat(tail);let R=ident(),seen=new Set(),wins=[];
 while(!seen.has(R.join())){seen.add(R.join());const W=mul(Q,R);wins.push(Math.min(...[0,1,2,3].map(i=>W[8*i+i+4])));R=mul(R,P);}
 let i=[...seen].indexOf(R.join());return {i,wins};
}
const tail=mat("TBT"),cube=mul(mul(tail,tail),tail);
ck(cube.join()===mul(cube,tail).join(),"permanent tail");
for(const [prefix,start] of [["BTTBTTTBTBTT",2],["BTTBTTTBTB",2],["BTTBTTTBTTB",2],["GBTBTTTBTBTTTBT",0]]){
 const q=repeat(prefix);
 ck(q.wins.slice(start).every(w=>w===3),"cyclic distance");
 ck(prefix.length+prefix.split("B").length-1===Math.ceil(4*prefix.length/3),"budget");
}
console.log("34-state potential and the three cyclic width residues verified.");
~~~
