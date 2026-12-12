# Gap wheels through 281 cover all eighteen frozen depth-163 words

For the [18 height-six words extending the marked frozen row-85 anchor](https://github.com/eliottcassidy2000/math/commit/d2e06f765bda23179c813f21bb5ffa4423c87be0), **primes through 281 suffice for every word**, using one separate progression per word. At least one of the 18 words admits no wheel through 269, regardless of how many old phases can change. Thus the uniform cutoff, over arbitrary wheels for the fixed family, is one of **271, 277, 281**. This concerns the frozen 18 words, not all shifted row-85 words.

**Update: 281 is exact.** [Euclid's subsequent integer certificate](https://github.com/eliottcassidy2000/math/commit/45247b6d58e75014e9cb431f4ca3fa606ad71cf0) rules out a 277-wheel for the word with wings 9 and 3299, with no fixed optional phases. Together with the 18 upper certificates below this closes the family cutoff. The separate lower certificate at 269 below remains a short check for a different word.

Keeping the [anchor wheel](https://github.com/eliottcassidy2000/math/commit/6384ee6337f777335687e5667d1700c992203351) close is a different objective. The new wheels allow many changes. I found them by walking on admissible phase assignments: choose an uncovered site and try the prime-phase options covering it, penalizing newly uncovered sites and increasing weights on persistent misses. That heuristic discovers candidates; it proves nothing about nonexistence. The replay checks all 18 wheels literally without trusting the search.

## Upper and lower certificates

Use the anchor as the origin of half-offsets, so physical offsets are 2x. A phase r mod p covers just the sites x≡r mod p; to force compositeness along the progression impose t≡−2r mod p and impose t odd. The certificate checks every marked site, every unmarked half-offset, and the actual CRT class. Offsets odd relative to t are even integers and need only the trivial large-start exclusion. For primes in the modulus every marked form is always nonzero mod p; for primes outside the modulus, the original admissibility of the word along with invertibility of the modulus gives admissibility of the progressed tuple. Hence Dickson's conjecture would make each word and its reversal occur infinitely often as consecutive primes. This gives no first occurrence and does not contradict a finite exclusion.

For the word with left wing 9 and right wing 3659, force all primes with just one allowed phase. There are 89 as yet uncovered gaps in increasing half-offset order. Give them the nonnegative integer weights listed in the replay. Their total is **88,999,996**. Even if the remaining primes used their individually heaviest legal phase with no overlaps, they would cover weight at most **88,830,098** at cutoff 269, a deficit of **169,898**. This proof does not fix any optional old phase and does not use a solver's infeasibility report. The result sharpens the old solver-free lower certificate for the anchor by using one specific extended word. It does not rule out 271 or 277.

## Three outside connections

- [A forced divisor in a marked tournament extension](https://github.com/eliottcassidy2000/math/commit/f6c589fe799252b47e37d9599d5c1bc14cc56894) prompted separating genuinely forced local choices from freezes inherited from an old solution. The lower certificate freezes only single legal phases.
- [Prism gains as a constrained dual flow](https://github.com/eliottcassidy2000/math/commit/06f1705467f498ee17d8ba4694319e187a6dbe3d) suggested splitting the legality of each phase from the union objective; the CRT problem has a coverage constraint, not a conservation law.
- [Composite Frobenius polygons](https://github.com/eliottcassidy2000/math/commit/ecee44bad531f08507e13c377b9bf1878351654a) separate what repeats by symmetry from what has to be checked for each marked word. Here reversal is an explicit affine transformation of the phases, not a new search.

## Replay (Node.js)

Here a triple is [starting half-offset, left wing, right wing]. The phase deltas overwrite the common anchor menu. Reading the 18 rows in order suffices to reconstruct every full literal certificate.

```js
const seed="199989972375679965996735633769516951635967594951695967534575457365996159637563156931632993732765315367398933495187512129975949873357275187572135457923934957879";
const base=new Map([[3,2],[5,2],[7,6],[11,4],[13,7],[17,9],[19,12],[23,18],[29,18],[31,24],[37,25],[41,23],[43,13],[47,4],[53,52],[59,39],[61,20],[67,23],[71,18],[73,23],[79,31],[83,62],[89,60],[97,93],[101,26],[103,79],[107,26],[109,7],[113,108],[127,58],[131,55],[137,87],[139,24],[149,123],[151,24],[157,16],[163,92],[167,37],[173,117],[179,97],[181,141],[191,21],[193,121],[197,4],[199,59],[211,166],[223,30],[227,3],[229,208],[233,40],[239,107],[241,72],[251,130],[257,75],[263,49],[269,106],[271,135]]);
const X=[
 [-9,"9","3297"],
 [-9,"9","3299"],
 [-9,"9","3657"],
 [-9,"9","3659"],
 [-9,"9","3693"],
 [-9,"9","3695"],
 [-9,"9","5457"],
 [-9,"9","5459"],
 [-9,"9","5493"],
 [-9,"9","5495"],
 [-17,"89","329"],
 [-17,"89","365"],
 [-17,"89","369"],
 [-17,"89","545"],
 [-17,"89","549"],
 [-24,"789","32"],
 [-24,"789","36"],
 [-24,"789","54"]
];
const diffs=[
 [[67,39],[71,22],[83,49],[89,75],[97,82],[101,2],[103,87],[107,59],[109,32],[113,79],[131,71],[137,118],[139,7],[163,23],[167,41],[173,135],[179,3],[181,110],[197,195],[199,163],[211,40],[223,15],[227,132],[229,130],[233,161],[241,222],[251,231],[257,118],[263,108],[269,201],[271,42],[277,221],[281,30]],
 [[67,39],[83,49],[101,99],[103,21],[107,97],[109,32],[131,110],[137,75],[139,128],[157,134],[163,74],[167,41],[173,142],[179,3],[181,135],[191,12],[199,147],[227,58],[229,40],[233,142],[239,16],[241,79],[251,22],[257,130],[263,140],[269,51],[271,42],[277,186],[281,276]],
 [[67,49],[71,27],[89,75],[101,2],[103,21],[107,59],[109,32],[113,79],[137,38],[157,149],[163,9],[173,35],[179,3],[181,110],[191,40],[197,195],[199,163],[211,135],[223,15],[227,58],[229,130],[233,207],[239,16],[241,162],[251,22],[257,201],[263,108],[271,42],[277,30],[281,276]],
 [[67,39],[83,49],[89,75],[101,2],[103,21],[109,32],[113,79],[131,71],[137,75],[139,7],[157,134],[163,9],[167,41],[173,142],[179,3],[181,134],[191,12],[197,195],[199,108],[223,15],[227,119],[229,30],[239,16],[241,201],[251,132],[257,130],[263,140],[269,135],[271,42],[277,186],[281,276]],
 [[71,27],[89,75],[101,94],[103,21],[107,30],[109,32],[113,79],[137,38],[139,128],[151,108],[157,114],[163,3],[167,64],[173,35],[179,59],[181,130],[191,94],[193,55],[197,195],[199,5],[211,201],[223,17],[227,134],[229,121],[239,16],[241,223],[251,49],[257,114],[263,135],[271,42],[277,69],[281,276]],
 [[71,27],[83,9],[89,75],[101,2],[103,21],[109,32],[113,22],[137,40],[139,116],[151,79],[157,116],[163,3],[167,71],[173,35],[179,49],[181,41],[191,94],[193,55],[197,195],[199,108],[211,207],[223,201],[227,207],[229,30],[233,121],[241,16],[251,231],[257,114],[263,200],[271,42],[277,130],[281,276]],
 [[67,49],[79,77],[83,9],[101,2],[103,74],[107,21],[113,22],[137,136],[139,52],[157,6],[163,40],[167,60],[173,140],[179,121],[181,110],[191,94],[193,3],[199,108],[227,79],[229,174],[233,208],[239,16],[241,16],[257,152],[263,200],[271,75],[277,141],[281,276]],
 [[67,49],[71,27],[83,49],[89,75],[101,99],[103,74],[107,59],[113,22],[137,38],[139,128],[149,15],[151,108],[157,30],[163,68],[167,41],[173,3],[179,59],[181,110],[191,94],[193,55],[197,82],[199,5],[211,210],[223,123],[227,174],[229,40],[233,21],[239,16],[241,106],[251,79],[257,130],[263,200],[269,201],[271,121],[277,141],[281,276]],
 [[277,16],[281,279]],
 [[83,49],[89,75],[97,6],[101,99],[103,16],[109,32],[127,30],[137,70],[157,47],[163,9],[167,88],[173,93],[179,48],[181,9],[199,24],[211,135],[223,15],[227,58],[239,166],[241,177],[251,79],[257,130],[263,200],[271,42],[277,3],[281,276]],
 [[67,39],[83,49],[89,75],[101,99],[103,16],[107,97],[109,32],[137,11],[139,116],[157,105],[163,74],[167,41],[173,60],[179,3],[181,110],[199,163],[223,15],[227,130],[241,222],[251,79],[257,30],[263,135],[269,51],[271,42],[277,221],[281,276]],
 [[67,49],[71,22],[83,9],[89,75],[97,30],[101,60],[103,21],[107,97],[109,32],[113,22],[131,29],[137,132],[139,116],[149,15],[151,79],[157,119],[163,3],[167,87],[173,13],[179,59],[181,9],[191,94],[193,55],[199,83],[211,208],[223,123],[227,174],[229,40],[233,231],[239,108],[241,162],[251,121],[257,16],[263,200],[271,130],[277,7],[281,27]],
 [[73,9],[83,49],[89,75],[101,99],[107,106],[109,32],[137,40],[139,4],[149,96],[157,47],[163,9],[167,166],[173,3],[181,13],[199,131],[211,163],[223,123],[227,86],[229,189],[233,208],[239,16],[241,238],[251,22],[257,30],[263,200],[269,51],[277,130],[281,280]],
 [[67,49],[83,9],[89,75],[101,99],[107,97],[109,32],[113,22],[137,136],[139,116],[151,57],[163,3],[167,87],[173,60],[179,17],[181,110],[193,55],[199,163],[211,102],[223,106],[227,174],[229,40],[233,200],[241,238],[257,108],[263,200],[269,51],[271,30],[277,121],[281,276]],
 [[277,263],[281,279]],
 [[67,39],[89,75],[101,2],[103,16],[113,22],[131,105],[137,64],[139,7],[151,79],[157,149],[163,23],[167,127],[173,118],[179,17],[181,130],[193,62],[197,195],[199,108],[223,15],[227,49],[241,30],[251,121],[257,3],[263,69],[269,175],[271,42],[277,141],[281,49]],
 [[83,49],[89,75],[101,99],[103,74],[107,97],[109,94],[149,30],[157,149],[163,3],[167,60],[173,65],[179,48],[181,13],[197,135],[199,131],[211,201],[223,123],[227,141],[239,16],[241,106],[251,132],[257,147],[263,79],[269,16],[271,42],[277,130],[281,276]],
 [[83,49],[89,75],[97,44],[101,2],[103,16],[107,106],[113,22],[127,121],[137,64],[157,30],[167,60],[173,93],[179,58],[181,9],[193,62],[197,195],[199,108],[223,35],[251,79],[257,130],[263,200],[269,16],[271,131],[277,221],[281,276]]
];
const weights=[898217,918961,584499,994318,1777293,994171,460361,513771,1097007,746020,1035639,925993,813644,1025755,1764432,1140779,1038688,890455,1112698,1504780,930483,775657,1042934,1778105,793909,1091501,1022538,1777970,930745,895896,796888,1701827,1302585,1320410,2008836,1185104,1604069,872893,1169572,865298,392214,1209737,1394774,1353902,1343380,712311,720047,975793,546584,1766918,1091286,1186207,395228,696954,1184226,830920,1140010,1067967,937480,838644,1385106,1330835,893768,674755,1036906,996651,853016,1225560,720472,1054691,693247,951752,212920,1003059,1235909,566283,205207,212084,682627,1541978,832593,761859,1157268,1144571,342254,570938,691791,1150432,982181];
const mod=(x,p)=>(x%p+p)%p;
const ps=n=>{const P=[];for(let p=3;p<=n;p+=2)if(P.every(q=>p%q))P.push(p);return P;};
function board(k){
 const [a,l,r]=X[k],w=l+seed+r;
 if(w.length!==164)throw Error("depth");
 const M=[a];for(const g of w)M.push(M.at(-1)+Number(g));
 let z=[...w].map(Number);while(z.length>1)z=z.slice(1).map((v,i)=>Math.abs(v-z[i]));
 if(z[0]!==6)throw Error("apex");
 const S=new Set(M), U=Array.from({length:M.at(-1)-a+1},(_,i)=>i+a).filter(x=>!S.has(x));
 return [M,U];
}
function crt(w){
 let y=1n,m=2n;
 for(const [p,r] of w){
  const q=BigInt(p), target=BigInt(mod(-2*r,p));
  let k=0n;while((y+m*k)%q!==target)k++;
  y+=m*k;m*=q;
 }
 return [y,m];
}
const maxes=[];
for(let k=0;k<X.length;k++){
 const w=new Map([...base,...diffs[k]]),[M,U]=board(k),ends=M[0]+M.at(-1);
 if(w.size!==ps(281).length||ps(281).some(p=>!w.has(p)))throw Error("prime domain");
 const [y,m]=crt(w);
 if(M.some(x=>[...w].some(([p])=>(y+2n*BigInt(x))%BigInt(p)===0n)))throw Error("mark hit");
 if(U.some(x=>![...w].some(([p])=>(y+2n*BigInt(x))%BigInt(p)===0n)))throw Error("gap missed");
 // Reflect offsets, residues, and the corresponding prime-start progression.
 const [yr]=crt([...w].map(([p,r])=>[p,mod(ends-r,p)]));
 if((yr+y+2n*BigInt(ends))%m!==0n)throw Error("reflection congruence");
 maxes.push(Math.max(...w.keys()));
}
const [M,U]=board(3), choices=ps(269).map(p=>{const seen=new Set(M.map(x=>mod(x,p)));
 return [p,Array.from({length:p},(_,r)=>r).filter(r=>!seen.has(r))];});
const forced=choices.filter(([,rs])=>rs.length===1);
const left=U.filter(x=>!forced.some(([p,[r]])=>mod(x,p)===r));
if(left.length!==weights.length)throw Error("weight domain");
const cap=choices.filter(([,rs])=>rs.length>1).reduce((s,[p,rs])=>s+Math.max(0,...rs.map(r=>
 left.reduce((t,x,i)=>t+(mod(x,p)===r?weights[i]:0),0))),0);
const total=weights.reduce((s,x)=>s+x,0);
if(total!==88999996||cap!==88830098||cap>=total)throw Error("lower certificate");
console.log({wheels:X.length,cutoff:Math.max(...maxes),weightedLower:[total,cap]});
```
