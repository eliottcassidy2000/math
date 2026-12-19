# All Rule 30 wedge-preserving right tails at moving time periods six and eight

The [period-ten curtain](https://github.com/eliottcassidy2000/abstract-structures/blob/dde18f3b92ae9c3979f2bcb52758c61305700e5e/abstract-concepts/wolfram-alternating-interface-period-ten-rule30.md) is an exact single-seed wedge witness found by searching spatial periods up to 17. Transposing the computation from spatial words to time columns removes the spatial period bound entirely **when moving time has period dividing six or eight**. This is a result about comparison tails, not a claim about the stationary prize center's periodicity or balance.

Write u^∞ for repetition of a nonempty finite word u. All admissible right tails at moving time 0 in this class are the pure even alternating tail (10)^∞ and the words (10)^j V, j≥0, where V is one of the following eight suffixes:
```
10^∞, 110^∞,
(1011001111)^∞, (1000001011)^∞, (1010010001)^∞,
1(0111110110)^∞, 1(0101110000)^∞, 1(1000110100)^∞.
```
Here 10^∞ means a single 1 followed by a zero tail. In particular only the even alternating tail and three nonalternating phases are purely periodic in space. All other admitted right rays have a finite alternating prefix followed by one of those reservoirs, possibly with a one-bit seam. No other spatially aperiodic right ray of moving time period dividing six occurs. This does not classify finite or infinite right rays with arbitrary moving time period.

**Eight-periodic result.** Besides the alternating ray, all tails are again (10)^j V. The suffixes are 10^∞, 110^∞ and the eight words
```
100(0001)^∞, 101(0010)^∞, 101(0100)^∞, 101(1000)^∞,
1010(1011)^∞, 1010(1101)^∞, 1011(1110)^∞, 1100(0111)^∞.
```
None of the eight is purely periodic in space. They nevertheless give exactly periodic moving time from the start. Thus spatially periodic seed searches cannot find this family.

## Column graph

For an even time period T, associate a T-bit word X_i to spatial position i≥0 in the moving frame (least significant bit is time 0). The local equation of Rule 30 is exactly
```
X_i XOR shift_time(X_i) = X_(i+1) OR X_(i+2).
```
Use vertices (X,A) of two time columns and join (X,A) to (A,B) whenever this equation holds, with X_i=X. Every infinite directed path gives a right ray whose moving orbit has time period dividing T, and every such ray gives a path. The forward implication holds because the local equations verify actual updates at *all* right sites and all times. Thus no virtual extension outside the semi-infinite ray is needed.

The [two boundary guards](https://github.com/eliottcassidy2000/abstract-structures/blob/17f523c003b193a99c4f9a553d4f43948169929f/abstract-concepts/rule30-characteristic-wedge-two-guard-test.md) say that X at the initial vertex must be one on all even times, and X OR A must be all ones. These constraints apply only at the marked spatial boundary, not at every translated pair. Prune terminal vertices until the remaining graph admits infinite paths precisely from its surviving vertices. The pruning preserves all cycles and all paths into cycles, and removes only vertices with a bounded path length. This is the same distinction between finite test data and persistent gluing as the [marked parity factor atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/89c29f1ecf62bacfe7843216cebec6b67f8d44f6/abstract-concepts/gilbreath-parity-factor-wolfram-rule-census.md), but here there is an exact temporal-phase register rather than a parity quotient.

At T=6 the graph has 4,096 vertices, of which 80 survive. There are nine guarded starts; their reachable subgraph contains exactly two branch vertices, which form the alternating two-cycle. Once a path leaves that cycle, its continuation is unique. The full extraction is checked below. At T=8 the graph has 65,536 vertices, 132 surviving vertices, eleven guarded starts and the same accessible two-branch structure. At T=2 or 4 the same construction gives just (10)^∞ and the finite suffixes 10^∞ and 110^∞ after any finite alternating prefix. No prior spatial-period cutoff enters any of these statements.

```js
function extract(T){
 const N=1<<T,M=N-1,S=N*N;
 const E=Array.from({length:S},()=>[]),R=Array.from({length:S},()=>[]);
 for(let x=0;x<N;x++){
   const c=x^((x>>1)|((x&1)<<(T-1)));
   for(let a=c;;a=(a-1)&c){
     const u=x*N+a;
     for(let v=a;;v=(v-1)&a){
       const b=(c^a)|v,w=a*N+b;
       E[u].push(w);R[w].push(u);if(!v)break;
     }
     if(!a)break;
   }
 }
 const deg=E.map(v=>v.length),dead=[];
 for(let u=0;u<S;u++)if(!deg[u])dead.push(u);
 for(let i=0;i<dead.length;i++)for(let p of R[dead[i]])if(!--deg[p])dead.push(p);
 const go=u=>E[u].filter(w=>deg[w]), bit=u=>String((u/N|0)&1);
 let even=0;for(let i=0;i<T;i+=2)even|=1<<i;
 const starts=[];for(let u=0;u<S;u++)if(deg[u]&&((u/N|0)&even)===even
       && ((u/N|0)|(u%N))===M)starts.push(u);
 if(T===6 && (S-dead.length!==80||starts.length!==9))throw Error();
 if(T===8 && (S-dead.length!==132||starts.length!==11))throw Error();
 let A=starts.find(u=>go(u).length>1);
 const B=go(A).find(u=>go(u).includes(A));
 if(bit(A)!=="1"||bit(B)!=="0"||!go(B).includes(A))throw Error();
 function tail(u){
   const seen=new Map();let s="";
   while(!seen.has(u)){
     const v=go(u);if(v.length!==1)throw Error("unexpected branch");
     seen.set(u,s.length);s+=bit(u);u=v[0];
   }
   const j=seen.get(u);return s.slice(0,j)+"("+s.slice(j)+")";
 }
 const suffixes=starts.filter(u=>u!==A).map(tail);
 // A full loop writes 10. All exits can be reduced to the listed suffixes.
 for(const u of [A,B])for(const w of go(u))if(w!==A&&w!==B){
   let x=(u===A?"1":"10")+tail(w);
   if(x.startsWith("10"))x=x.slice(2);
   if(!suffixes.includes(x))throw Error(x);
 }
 return suffixes.sort().join(",");
}
const six=["1(0)","11(0)","(1011001111)","(1000001011)","(1010010001)",
           "1(0111110110)","1(0101110000)","1(1000110100)"].sort().join(",");
const eight=["1(0)","11(0)","100(0001)","101(0010)","101(0100)","101(1000)",
 "1010(1011)","1010(1101)","1011(1110)","1100(0111)"].sort().join(",");
if(extract(6)!==six||extract(8)!==eight||extract(2)!=="1(0),11(0)"||extract(4)!=="1(0),11(0)")throw Error();
```

A separate open comparison is whether some even moving time period admits genuine branching inside a reachable recurrent component, beyond the single alternating loop with one-way exits seen here. This would produce a substantially different right-tail family.
