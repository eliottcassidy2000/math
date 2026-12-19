# Three cap-ten Gilbreath blocks have a genuine hypergraph obstruction

The [pair-separation theorem](https://github.com/eliottcassidy2000/math/blob/710e52df279667f14e4a892ba0c1e018a414f46a/research/littlewood-gilbreath-frontier-actual-anchor-separation-and-triplets.md) gives a minimum of 19,409,079,690 between possible starts of the four width-46 frontier tapes. Allow three starts with **arbitrary** positive spacings and any mixture of orientations and internal choices. The exact smallest congruence-admissible first-to-last distance is **271,727,115,660**. In contrast, demanding only that every pair be admissible gives **135,044,760,354**. All six triples attaining that smaller pairwise distance cover every residue mod 43 when the third block is included; two also cover mod 37. Thus a pairwise graph misses a concrete triple obstruction.

Writing A for the forward offset-78 variant and B for the offset-82 variant, the eight sharp configurations are:

- Earlier tape B, and each of the middle and last independently A or B, at successive distances **159,065,216,310** and **112,661,899,350**.
- Their four reflections, with the two distances reversed and the last tape the reflection of B.

The sharply admissible triples are very asymmetric; the previously computed equally spaced same-type triples take far more space.

## Finite exhaustiveness

Every tape already forces its anchor into the unique class for that orientation modulo 223,092,870. For each of the 16 ordered tape pairs, enumerate positive admissible starts relative to the first anchor up to 271,727,115,660. Sort these 61 admissible pair events by the later offset. For each candidate last event, test each earlier event with the same first tape as a candidate middle stage. For pairwise feasibility test the missing middle-to-last pair. For actual triple feasibility test the union on the prime wheel. At most 141 sites can be marked, so the finite primes through 141 suffice. The algorithm processes distances in order and checks all ties at the first success.

This gives an unconditional lower bound on first-to-last distance if three actual occurrences start above 139, including when there are other prime blocks between them. As in the pair result, each sharp congruence configuration admits distinct-prime CRT guards for all interlopers inside the three disjoint windows, so simultaneous consecutive-prime realization at that separation follows from Dickson, not from this finite test. The failed pairwise configurations are a precise instance of local relations not composing to a group relation on the same prime tape.

## Replay

```js
function replay(){
const A=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],B=A.map(x=>x===78?82:x),reverse=a=>a.map(x=>292-x).reverse(),C=[A,B,reverse(A),reverse(B)], M=223092870,C0=[148333291,148333291,74759287,74759287];
const P=Array.from({length:140},(_,i)=>i+2).filter(p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;});
const F=P.map(p=>(1n<<BigInt(p))-1n), H=P.map(p=>C.map(O=>Array.from({length:p},(_,h)=>O.reduce((B,o)=>B|(1n<<BigInt((o+h)%p)),0n))));
const off=(a,b)=>(C0[b]-C0[a]+M)%M;
function ok(i,j,h,k=null,z=0){
 for(let t=0;t<P.length;t++){const p=P[t],v=H[t][i][0]|H[t][j][h%p]|(k===null?0n:H[t][k][z%p]);
 if(v===F[t])return false;}
 return true;
}
function go(cap){
 const events=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){const o=off(i,j);for(let h=o||M;h<=cap;h+=M)if(ok(i,j,h))events.push({i,j,h});}
 events.sort((a,b)=>a.h-b.h);
 let tests=0,sol=[],bound=Infinity;
 const hist=Array.from({length:4},()=>[]);
 for(const {i,j,h} of events){if(h>bound)break;for(const b of hist[i]){if(b.h>=h)break;tests++;if(!ok(i,b.j,b.h,j,h))continue;bound=h;sol.push({i,j:b.j,k:j,a:b.h,b:h-b.h,H:h});}hist[i].push({j,h});}
 return {size:events.length,tests,sol};
}
function pairGo(cap){
 const events=[];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){const o=off(i,j);for(let h=o||M;h<=cap;h+=M)if(ok(i,j,h))events.push({i,j,h});}
 events.sort((a,b)=>a.h-b.h);
 let tests=0,sol=[],bound=Infinity;
 const hist=Array.from({length:4},()=>[]);
 for(const {i,j,h} of events){if(h>bound)break;for(const b of hist[i]){if(b.h>=h)break;tests++;if(!ok(b.j,j,h-b.h))continue;bound=h;sol.push({i,j:b.j,k:j,a:b.h,b:h-b.h,H:h});}hist[i].push({j,h});}
 return {size:events.length,tests,sol};
}
const full=go(271727115660),pair=pairGo(271727115660);
if(full.sol.length!==8||full.sol.some(s=>s.H!==271727115660)||pair.sol.length!==6||pair.sol.some(s=>s.H!==135044760354))throw Error("diameter");
const blockers=pair.sol.map(s=>P.filter((p,t)=>(H[t][s.i][0]|H[t][s.j][s.a%p]|H[t][s.k][s.H%p])===F[t]));
if(blockers.some(row=>!row.includes(43)))throw Error("43");
return {full,pair,blockers};}
console.log(replay());
```
