# A 69-cut window for the 16-unit endpoint carry

In the finite five-row cap-36 panel, [the three-cut witness](https://github.com/eliottcassidy2000/math/blob/0bb2f0091695831cfa0d47d55f438e17812bfc09/research/gilbreath-exact-endpoint-beats-threshold-outside-eligible-palette.md) fixes the true prefix through cut 29. At 1985 an upper read leaves one six-slot state with two carries, differing by 16 in the endpoint coordinate. Replacing that read by equality keeps the larger carry only.

Among *all* later cuts through 8192, exactly the 69 consecutive cuts **5803–5871** distinguish those two choices with an upper read. Every one has the same sharp margin: the minimum bad endpoint excess is +16 with the exact middle read, 0 (equality) with the upper middle read. Here minima range over whole compatible bad tapes, not merely extendible prefixes in an unbounded model.

Reason: once the shallow state at 1985 is fixed, both carries admit exactly the same future gap words. Thus the two minima differ by 16 at every later cut, even when restricted to words that reach the panel end. The disagreement set is where the upper curve is ≤0 and the exact curve is >0. The replay below calculates the exact curve in half-gap units: forward min-plus costs, backward unweighted suffix reachability. All its values are multiples of 8, so only the value 8 can give an observer discrepancy. The window reflects one persistent carry, not 69 independent checks; a single upper read anywhere in it suffices with the exact middle reading. Outside it, the two options agree about viability for one later upper read, although multiple reads jointly are a different question.

Append this code to the cited exact endpoint implementation through the definition of `mask`, inside a function:

~~~js

const seed=earlyBits(29).P;
let P=seed; const M=1985;
for(let n=cut+1;n<=M;n++){const Q=new Map(),u0=(actual[n-1]&7)||8;for(const [a,v] of P)arcs(a,n,(b,u)=>{const w=(v<<BigInt((u-u0)/8))&(n===M?((bits[n]<<1n)-1n):mask);if(w)Q.set(b,(Q.get(b)??0n)|w)});P=Q;}
const [state,w]=[...P][0];if(P.size!==1||w!==(bits[M]|(bits[M]>>1n)))throw Error("not two");
let F=new Map([[state,pref[M]]]), snap=[];
for(let n=M;n<=N;n++){
 snap[n]=F;
 if(n===N)break;
 const Q=new Map();for(const [a,v] of F)arcs(a,n+1,(b,u)=>{const w=v+u;if(w<(Q.get(b)??Infinity))Q.set(b,w)});F=Q;
}
let B=new Set(F.keys()),marks=[];
for(let n=N;n>M;n--){
 let best=Infinity;for(const [a,v] of snap[n])if(B.has(a))best=Math.min(best,v);
 marks[n]=best-pref[n];const Q=new Set();for(const a of snap[n-1].keys())arcs(a,n,b=>{if(B.has(b))Q.add(a)});B=Q;
}
const idx=marks.flatMap((x,i)=>x>0&&x<=8?[i]:[]);
const dif={};for(const x of marks.slice(M+1))dif[x]=(dif[x]||0)+1;
if(idx.length!==69||idx.some((x,i)=>x!==5803+i))throw Error("window mismatch");
return {idx,dif};
~~~