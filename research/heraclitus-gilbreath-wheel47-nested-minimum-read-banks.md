# Every minimum row-80 raw bank has a unique optimal retirement schedule

Same actual-reference 262,144-gap fixture, gap bands and parities, start 3, linked 47-wheel, and no endpoint data as the [fixed raw bank staircase](https://github.com/eliottcassidy2000/math/blob/7b6a9c5b8febd6dab446687de0372ace531ddcf0/research/heraclitus-gilbreath-wheel47-exact-read-deadline-and-erasure-staircase.md). This is a different question from [Hadamard's adaptive erasure budget](https://github.com/eliottcassidy2000/math/blob/a95f91f3e41a20de462e5bbceb9f89594bd740a3/research/hadamard-gilbreath-wheel47-adaptive-erasure-read-staircase.md) and [Lagrange's fourteen interval bits](https://github.com/eliottcassidy2000/math/blob/d531031195f588a3f07bff1e4754681a70cec6a0/research/lagrange-gilbreath-row80-sharp-fourteen-interval-bits.md): the physical instrument here remains a named exact gap read, and the bank is fixed when a deadline is chosen.

**Result.** Each of the 3,145,728 optimal 23-read banks at row 80, and each of the 324 optimal fixed 50-read one-erasure banks, can only shrink while remaining optimal at every row through 128. Each has exactly one such schedule. Even the next step is unique among subsets of its current bank. For a coordinate that occurs in more than one initial bank, the retirement row is independent of which initial bank was chosen (47 coordinate labels for ordinary banks; 57 for the erasure banks). Thus one can annotate each initial coordinate with a last-use depth. This is compatibility of minimum fixed banks for one known tape, not an online discovery claim or a proof for infinite prime rows.

Not every later optimum can be obtained this way. For example 36 one-erasure plans are optimal at row 85, but only six occur by retiring tests from an optimal row-80 plan. In the changing group, five of six later local optima need an address the early optimum never queries.

**Proof and replay.** Local clause E is live when its true-reference coalescence depth exceeds the requested row. Read banks meet each live clause once (respectively twice). A containing clause is redundant for either demand. Split by the exact live-frontier groups of the [source replay](https://github.com/eliottcassidy2000/math/blob/be221769285ec7f445a5470a6841f49720cf63b9/research/heraclitus-gilbreath-wheel47-exact-binary-deadline-distribution.md), so both feasibility and minimum costs factor. Within each group enumerate all minimum banks at each depth, retain the ones contained in the preceding bank, and follow them from each initial optimum; independently verify consistent retirement by coordinate. The equality of local sizes in unaffected groups and additivity of minima make these local tests both necessary and sufficient. This is not a property of arbitrary shrinking hypergraphs: earlier clauses {u,a},{u,b},{a,x},{a,y},{b,z},{b,w} have unique minimum {a,b}, but retaining only the first two gives unique minimum {u}.

Use the 4,555 [group, life, edits] triples named in the fixed-bank note as L:
```js
function nested(L) {
 const G=new Map();
 for(const [g,d,E] of L){if(!G.has(g))G.set(g,[]);G.get(g).push([d,E]);}
 const out=[];
 for(let q=1;q<=2;q++){
   let ways=1n,row85=1n;const retirement=new Map();
   for(const H of G.values()){
     let tracks;
     for(let t=80;t<=128;t++){
       const live=H.filter(([d])=>d>t).map(([,E])=>E).sort((a,b)=>a.length-b.length);
       const F=[];for(const E of live)if(!F.some(A=>A.every(x=>E.includes(x))))F.push(E);
       const V=[...new Set(F.flat())];if(V.length>9)throw Error("ground size");
       let opt=[],n=Infinity;
       for(let m=0;m<2**V.length;m++){
         const B=V.filter((_,j)=>m>>j&1);
         if(B.length>n||!F.every(E=>E.filter(x=>B.includes(x)).length>=q))continue;
         if(B.length<n){n=B.length;opt=[];}opt.push(B);
       }
       if(t===80){tracks=opt;ways*=BigInt(opt.length);continue;}
       tracks=tracks.map(B=>{
         const C=opt.filter(A=>A.every(x=>B.includes(x)));
         if(C.length!==1)throw Error("nonunique or absent continuation");
         for(const x of B)if(!C[0].includes(x)){
           if(retirement.has(x)&&retirement.get(x)!==t)throw Error("retirement");
           retirement.set(x,t);
         }
         return C[0];
       });
       if(t===85)row85*=BigInt(new Set(tracks.map(B=>[...B].sort((a,b)=>a-b).join())).size);
     }
   }
   out.push([String(ways),retirement.size,String(row85)]);
 }
 return out;
}
const out=nested(L);
if(out[0][0]!=="3145728"||out[0][1]!==47||out[1].join()!=="324,57,6")throw Error(JSON.stringify(out));
```
