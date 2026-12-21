# A full-frame admissible quartet at sharp half-gap cap seven

Keep the 527 mod 1155 root phase and half-span 625. Preserve the original 277–295 quartet, with its marked history `5424` and common suffix `34`. There is a common admissible envelope of 117 positions, in which every one of the four branches retains 115 positions. The four complete tapes all give the same fourth-row word and terminal state. This puts a genuine non-singleton observation fiber at the sharp carrier cap, with no prime-divisibility obstruction to any branch. It does **not** also retain the separate quartet at 340; [the two-window mixed repair has a different cap](https://github.com/eliottcassidy2000/math/blob/7ed9acfe11e938d739d18577351ee792aa252872/research/riemann-gilbreath-mixed-quartets-mod17-sharp-cap11.md).

The bridges listed below are the same in all four tapes. To obtain them, delete one congruence class at each successively added prime, retaining all quartet positions and both bridges. Among allowed classes prefer smaller shortest-bridge total, then larger number of bridge paths. The certificate requires none of that search. It checks all chosen residues through prime 113. Every larger prime exceeds 117, so the entire envelope omits a residue automatically. Conversely, cap 6 is blocked already by 13 even with the phase free, as in the [carrier-phase census](https://github.com/eliottcassidy2000/math/blob/a527ecf45631d38ad9064e4d22f5bd44b96453b5/research/cauchy-gilbreath-span625-carrier-prime-pair-obstructions.md).

For a single branch the displayed phases leave 64 skipped odd positions not yet forced composite. Assign one distinct prime greater than 1250 to each such position, making the root its negative physical offset at that prime. None of these guards hits a retained position, since the entire physical span is 1250. CRT gives a progression for that branch. The retained linear forms on the progression are admissible: primes dividing the progression modulus were guarded, and all other primes exceed the tuple size. Under Dickson's conjecture each of the four tapes occurs in actual consecutive primes on its own progression. This is conditional and says nothing about the left wall rooted at 2.

```js
const bridges=[[0,7,12,18,25,31,36,43,46,52,57,63,67,73,78,85,87,93,100,106,112,117,123,130,136,142,148,151,157,163,168,175,180,186,192,196,201,208,213,220,225,232,238,243,247,253,255,262],[295,301,306,313,318,322,327,333,340,346,351,357,361,366,373,378,385,390,397,403,408,415,421,423,430,436,442,448,453,460,466,472,477,483,487,492,498,505,511,516,522,528,535,541,546,553,558,565,571,577,582,585,592,597,603,610,616,618,625]];
const phases=[[13,7],[17,11],[19,12],[23,17],[29,21],[31,6],[37,6],[41,7],[43,21],[47,17],[53,30],[59,57],[61,4],[67,46],[71,45],[73,10],[79,60],[83,26],[89,1],[97,3],[101,8],[103,1],[107,4],[109,24],[113,6]];
const all=[[2,1],[3,527%3],[5,527%5],[7,527%7],[11,527%11],...phases];
const prime=q=>q>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(q))-1)},(_,i)=>i+2).some(d=>q%d===0);
const need=Array.from({length:114},(_,i)=>i+2).filter(prime);
if(all.map(x=>x[0]).join()!==need.join())throw Error("all primes through 113");
const viable=s=>all.every(([q,r])=>(r+2*s)%q);
const U=new Set(),obs=new Set(),end=new Set();
for(const c of ["335","353","515","533"]){
 let t=262,g=[...bridges[0],...[..."5424"+c+"34"].map(k=>t+=Number(k)),...bridges[1].slice(1)];
 if(g.length!==115||g[0]!==0||g.at(-1)!==625||!g.every(viable))throw Error("carrier");
 let E=[],w="";
 for(let i=1;i<g.length;i++){
   let x=g[i]-g[i-1];if(x<1||x>7)throw Error("cap");
   let A=[x];for(let y of E)A.push(x=Math.abs(x-y));
   if(A.length===5)w+=A.pop();E=A;
 }
 obs.add(w);end.add(E.join());g.forEach(x=>U.add(x));
 let G=new Set(g),skip=Array.from({length:626},(_,s)=>s).filter(s=>!G.has(s)&&viable(s));
 if(skip.length!==64)throw Error("guards");
}
if(U.size!==117||obs.size!==1||end.size!==1)throw Error("fiber");
```
