# A single all-cap record can hide Fibonacci-many safe sets

For an inverse collar at cap h, write its safe word as the indicator on nonnegative incoming integers through the last safe input, in order. The [all-cap top-interval profile](gilbreath-collar-all-cap-logarithmic-record-profile.md) is logarithmic in total companion height. That does not compress the *whole* word. In fact, for every fixed h≥1, take the first companion h+1, then any tail of companions from {1,2,3} with total n. All such collars have the same total S=h+1+n and the same single record (h+1,0). Yet the exact number of safe words at cap h is
```
F_(floor(n/2)+3) − 1,     F_0=0, F_1=1.
```
Consequently even given the complete top intervals at **every cap**, an exact membership summary for this family needs n·log₂(φ)/2−O(1) further bits in the worst case, where φ is the golden ratio.

## Prepend rule and finite language

The first companion gives the word 0 followed by 2h+1 ones. Inverting a later companion c replaces a word y by
```
y[c] y[c−1] … y[1]  y .
```
This follows directly from x↦|x−c|: the upper branch translates the old word untouched. Since c≤3, the first four bits suffice to determine the new first four and the prepended string. No later deficit makes a new positive record, as c−P≤3−(h+1)≤1.

To count words without counting duplicate parses, reverse the *whole* prepended section. Then it is emitted in chronological order, and a step emits y[1]…y[c]. The reachable four-bit states are
```
0111, 1011, 1101, 1110, 0101, 1010, 1111.
```
Split each multi-bit emission into single-letter transitions, with only the original seven states accepting. This gives a 28-state nondeterministic automaton. Determinizing and merging equal future languages gives the table below (initial 0; only state 1 rejects). The accompanying replay constructs the automaton from the prepend rule, so the count is not inferred from a finite sequence.

```
state    read 0   read 1
    0         1        2
    1         1        1
    2         3        4
    3         1        5
    4         1        6
    5         7        4
    6         0        8
    7         1        9
    8         1       10
    9         7        1
   10         0       11
   11         1       11
```

Let B=1/(1−z), and let f_i count accepted continuations by length. The table gives f₇=f₉=f₁₁=B, then f₄=B+A f₀ and f₀=B+A f₄ for A=z²(1+z²). Hence the generating function is
```
f₀(z)= 1/[(1−z)(1−z²−z⁴)] .
```
Summing Fibonacci coefficients of even powers gives the stated formula. There is also ambiguity at fixed *width*: either macro (1,3,2) or (2,1,3) returns to the first four bits 0111 while prepending respectively 011101 or 011111. A sequence of k macros gives 2^k safe words with width 1+3k and total h+1+6k, sharing the entire top-interval profile.

## Exact worst-case verdict runs at fixed mass

For arbitrary collars of total S, the maximum number of safe components at cap h is **1+floor(max(0,S−h)/2)**. In fact if any hole occurs, the top interval starts at S−2P−h≤S−h, and the highest hole is at most S−h−1. A binary prefix below that hole can have at most ceil((S−h−1)/2) other safe components. The collar (h+1,1,…,1), with n=S−h−1 copies of 1, attains it: on incoming x≤n, the first n forward folds give (n−x) mod 2, so the verdict alternates and x=n is unsafe. If S≤h the safe set is an initial interval. The same construction gives the sharp maximum number of verdict runs, including the infinite final unsafe tail: **2+max(0,S−h)**. Hence the worst clean adaptive threshold-query price at fixed mass is exactly ceil(log₂(2+max(0,S−h))) by the [run-boundary query rule](ramanujan-gilbreath-collar-transition-rank-and-threshold-budget.md).

These are model collars, not a claim that their companions are consecutive-prime antidiagonals. The point is that a tiny exact summary for the top frontier can still leave a linearly large amount of independent information about the lower safety decisions.

## Automaton replay
```js
function build(){
 const names=["0111"],graph=[];
 for(let i=0;i<names.length;i++){
  const s=names[i];graph.push([]);
  for(let c=1;c<=3;c++){
   const out=s.slice(1,c+1).split("").reverse().join(""),next=(out+s).slice(0,4);
   if(!names.includes(next))names.push(next);
   graph[i].push([names.indexOf(next),s.slice(1,c+1)]);
  }
 }
 const N=names.map(()=>[[],[]]);for(let i=0;i<graph.length;i++)for(const [j,w] of graph[i]){
   let u=i;for(let k=0;k<w.length;k++){let v=j;if(k+1<w.length){v=N.length;N.push([[],[]]);}N[u][+w[k]].push(v);u=v;}
 }
 const D=[[0]],T=[],Fi=[];
 for(let i=0;i<D.length;i++){
   let V=D[i];Fi[i]=V.some(j=>j<names.length);
   T[i]=[0,1].map(d=>{let a=[...new Set(V.flatMap(j=>N[j][d]))].sort((a,b)=>a-b),k=D.findIndex(x=>x.join()===a.join());if(k===-1){k=D.length;D.push(a)}return k;});
 }
 let g=Fi.map(x=>x?1:0);for(;;){let name=[];const h=T.map(([a,b],i)=>{const key=[g[i],g[a],g[b]].join();if(!name.includes(key)) name.push(key);return name.indexOf(key);});if(h.join()===g.join())break;g=h;}
 const t0=[],f0=[];for(let i=0;i<T.length;i++){const [a,b]=T[i];t0[g[i]]=[g[a],g[b]];f0[g[i]]=Fi[i];}
 let x=f0.map((_,i)=>BigInt(i===0)),seq=[];for(let k=0;k<60;k++){seq.push(x.reduce((s,v,j)=>s+(f0[j]?v:0n),0n));let y=x.map(()=>0n);t0.forEach(([a,b],i)=>{y[a]+=x[i];y[b]+=x[i]});x=y;}
 return {names,nfa:N.length,dfa:D.length,t0,f0,seq}
}
const A=build();
if(A.nfa!==28||A.dfa!==14||A.t0.length!==12)throw Error("state count");
let f=0n,g=1n,F=[f,g];for(let k=2;k<40;k++)F.push(F[k-1]+F[k-2]);
for(let n=0;n<A.seq.length;n++)if(A.seq[n]!==F[(n>>1)+3]-1n)throw Error("Fibonacci");
console.log(A.t0,A.f0,A.seq.slice(0,16).map(String));
```
