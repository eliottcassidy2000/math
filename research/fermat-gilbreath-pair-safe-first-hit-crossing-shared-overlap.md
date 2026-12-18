# A common physical overlap can retain or destroy pair-safe first-hit relocation

This answers the Slack follow-up at 1797602212.516719. We fix the cap-291 hub and the prime triple 199,241,263. Each named window may choose its *own* coherent phase for each prime, but every shared physical choice block must use the same route on both sides. An edit restricts one common block's domain, not two independent copies. The three pair tests must each glue on one physical union tape throughout the two whole windows (the three pairs can use different tapes, as in the previous first-hit question).

For the **joint triple prefix clock**, truncate both windows at the same physical endpoint h, testing no future endpoints. The first failure is the least h with no shared word and phase tuple on either window simultaneously. Phase freedom in a window extends only over its own prefix. This distinction from freezing full-depth phases is essential. Endpoint numbering starts at zero.

## Exact equal-window obstruction and positive unequal-window construction

For two length-seven windows starting at 0 and lag ℓ (in complete returns), ℓ=1,2,3 do not even have full pair-safe gluing: both pairs containing 199 already conflict on the overlap, even without edits. At ℓ=4,5,6 all three pairs glue uniquely in phase. There are 42,27,12 proper single common-block domain restrictions that preserve those three pairwise gluings.

However **no number** of pair-safe edits confined to their overlap changes the first joint failure 1205. In each case the original late surviving left phase tuple (186,198,32) can be paired through endpoint 1204 with a right phase tuple that works for *every* individually pair-safe restriction on every shared block. The right witnesses at lags 4,5,6 respectively are (6,2,20), (8,2,2), (3,2,2). This is much stronger than checking single replacements. The counts of all such universal phase pairs are 10,024; 183,828; 2,907,498. No joint prefix can reach endpoint 1205 because even the unrestricted left window cannot.

The relocation **does** survive a genuinely crossing unequal overlap: a seven-return window starting at 0 and a five-return window starting at 3, so the right end lies one return beyond the left. They share returns 4..7, or absolute choice blocks 16..35 (one-based). The three pairs have respectively 14,8,111 possible *joint* full-window phase choices. The unedited first joint failure remains 1205.

Exactly 66 proper single shared-block restrictions preserve all full pair gluings. Of these only (absolute block 16, mask 1 or 3) move the joint first failure to 1163. There are precisely 2,042 compatible two-block restrictions at distinct shared addresses; just two attain the sharp earliest endpoint 1090:

    {(16,1),(18,1)} and {(16,3),(18,1)}.

Mask 1 is literal digit 0. The first construction forces the same two digits on both sides of the overlap, not independent repairs. The total shift is 115 half-gaps. The universal lower bound also survives: left phases (25,8,32), right (73,19,20), give a common prefix through endpoint 1089 under *every* individually pair-safe shared-block restriction (and therefore under all jointly pair-safe menus, including arbitrarily many edits). There are 1,260 such right-phase witnesses for that left phase. This proves optimality without enumerating all products of domains.

For an explicit full pair-safe check at the two singleton replacements: the first pair can use right phases (73,8), the second (73,32), and third (8,32), conjoined with their corresponding unique full left pairs (25,16), (25,32), (198,32). All their intersection masks contain the chosen digit at both shared blocks. Thus the first failure of each pair remains outside both whole windows, not just the common prefix.

## Proof mechanism

Use the [five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). All choices of a segment have the same duration and offset advance. Each prime phase at a fixed prefix yields exactly one Cartesian product of allowed masks, or fails on a deterministic block. The prime-phase mask construction must read every endpoint up to h, including endpoints inside a partially read segment. Combine the three phases by intersection at each block; retain their names. Shift the right mask vector by the marked lag; on the overlap intersect it with the left vector.

A full pair-safe edit is one whose retained domains intersect a **single common pair phase box** across both windows; for two edits, the same box must work at both. The original [first-hit theorem](https://github.com/eliottcassidy2000/math/blob/3f20192b0bd8fa86cf2e502fa86098b49b3e74d7/research/fermat-gilbreath-hub-pair-safe-first-joint-failure-relocation.md) gives the left cap 1205. On unequal overlap the exact prefix census is

| Endpoint h | Compatible joint triple phase pairs before edits | Individually pair-safe single edits that forbid every such pair |
|---|---:|---|
|1204|2556| (16,1),(16,3) |
|1163|4128| (16,1),(16,3) |
|1162|11949| none |
|1090|296618| none |
|1089|425494| none |

Counts are coherent phase-pair assignments with at least one physical witness, not counts of physical words. For one edit it suffices to pool the mask of that named block over the coherent phase-pair witnesses; for two edits this pooling loses information. The replay instead assigns a bitset of coherent phase pairs to each edit and intersects those bitsets. The two minimizing edit pairs are exactly the pair-safe pairs with empty intersection at 1090. Universal common-prefix witness establishes the lower bound even for arbitrarily many restrictions. A missing endpoint is a physical rejection, not a time extrapolation.

These are fixed-bank arithmetic word results, not actual consecutive-prime realizations and not a proof at the leading prime-2 wall.

## Standalone exact replay

```js
function compile(){
 const W=7*11*13,N=9*W,a=15,b=162,x0=9,hub=5092,m=z=>(z%W+W)%W,ok=z=>[7,11,13].every(p=>m(z)%p);
 const A=Array.from({length:N},()=>[]),B=Array.from({length:N},()=>[]);
 for(let j=0;j<9;j++)for(let r=0;r<W;r++){let x=x0+a*j,e=j%2;if(!ok(r-2*x)||!ok(r+2*b*e)||!ok(r+2*x+2*b))continue;
 for(let k of [j-1,j+1])if(k>=0&&k<9){let y=x0+a*k,z=m(r+2*(x+y)+2*b);
 if(!ok(z-2*y)||!ok(z+2*b*(k%2))||!ok(z+2*y+2*b))continue;let s=j*W+r,t=k*W+z;A[s].push(t);B[t].push(s)}}
 function reach(L){let seen=new Set([hub]),Q=[hub];for(let u of Q)for(let v of L[u])if(!seen.has(v)){seen.add(v);Q.push(v)}return seen}
 const fw=reach(A),bw=reach(B),C=new Set([...fw].filter(v=>bw.has(v))),words=[];
 function go(u,S){for(let t of A[u])if(C.has(t)){if(t===hub)words.push(S.slice());else go(t,[...S,t])}}go(hub,[hub]);
 const marks=words[0].filter(t=>words.every(w=>w.includes(t))),blocks=[],x=u=>x0+a*Math.floor(u/W),e=u=>Math.floor(u/W)%2;
 for(let i=0;i<marks.length;i++){let choices=new Set,base=0;for(let w of words){let l=w.indexOf(marks[i]),h=i+1<marks.length?w.indexOf(marks[i+1]):w.length;base=w.slice(0,l).reduce((n,u)=>n+4*x(u)+324,0);choices.add(w.slice(l,h).join(','))}
 blocks.push([...choices].map(q=>{let P=base,O=[P];for(let u of q.split(',').map(Number)){O.push(P+2*(x(u)+162*e(u)));P+=4*x(u)+324;O.push(P)}return O}))}
 if(words.length!==108||marks.length!==69)throw Error('compiler');return blocks;
}
const blocks=compile(),P=[199,241,263],off=[];let z=0;for(let b of blocks){off.push(z);z+=b[0].length-1}
function phaseData(h){const S=blocks.length,n=Math.ceil(h/180),active=[];for(let ret=0;ret<n;ret++)for(let b=0;b<S;b++){let k=ret*S+b,t=off[b]+180*ret;if(t>h)continue;let d=blocks[b].length,cols=blocks[b].map(w=>w.slice(0,Math.min(w.length,h-t+1)).map(o=>o+60060*ret));active.push({k,t,d,cols})}
 return P.map(p=>Array.from({length:p},(_,r)=>{let a=[];for(let x of active){let mask=0;for(let i=0;i<x.d;i++)if(x.cols[i].every(o=>(r+o)%p))mask|=1<<i;if(!mask)return null;if(x.d>1)a.push(mask)}return {r,a}}).filter(Boolean))}
function* rows(h){const A=phaseData(h);for(let x of A[0])for(let y of A[1])for(let z of A[2]){
 let m=x.a.map((v,i)=>v&y.a[i]&z.a[i]);if(m.every(Boolean))yield {t:[x.r,y.r,z.r],m};
}}
const F=phaseData(1260),pairs=[];
for(let i=0;i<3;i++)for(let j=i+1;j<3;j++){
 let L=[];for(let u of F[i])for(let v of F[j]){let V=u.a.map((x,k)=>x&v.a[k]);if(V.every(Boolean))L.push({i,j,t:[u.r,v.r],V})}
 if(L.length!==1)throw Error('unique phase pair');pairs.push(L[0]);
}
function glue(m,lag){const R=phaseData(m*180),g=5*lag;
 return pairs.map(({i,j,V})=>{let L=V.slice(g),out=[];for(let u of R[i])for(let v of R[j]){
  let M=u.a.map((x,k)=>x&v.a[k]&(L[k]??7));if(M.every(Boolean))out.push({t:[u.r,v.r],M});
 }return out});
}
const rad=[3,3,2,2,3];
function domains(G,lag){let D=[],edits=[];for(let i=5*lag;i<35;i++){
 let all=(1<<rad[i%5])-1,ds=Array.from({length:all},(_,d)=>d+1).filter(d=>G.every(x=>x.some(q=>q.M[i-5*lag]&d)));
 D.push(ds);for(let d of ds)if(d<all)edits.push([i+1,d]);
}return {D,edits}}
function* joint(h,lag){let g=5*lag,L=[...rows(h)];for(let y of rows(h-180*lag))for(let x of L){
 let m=y.m.map((v,i)=>v&x.m[g+i]);if(m.every(Boolean))yield {L:x.t,R:y.t,m};
}}
const H=1204;
let eql=[];
for(let lag=1;lag<=6;lag++){
 const G=glue(7,lag);if(G.some(x=>!x.length)){eql.push([lag,G.map(x=>x.length)]);continue}
 let {D,edits}=domains(G,lag),count=0,univ=0,w=null;
 for(let q of joint(H,lag)){count++;if(q.m.every((v,i)=>D[i].every(d=>d&v))){univ++;w??=[q.L,q.R]}}
 eql.push([lag,G.map(x=>x.length),edits.length,count,univ,w]);
}
console.log('equal',JSON.stringify(eql));
const lag=3,g=15,G=glue(5,lag),{D,edits}=domains(G,lag);
function one(h){let u=Array(35-g).fill(0),n=0;for(let q of joint(h,lag)){n++;q.m.forEach((v,i)=>u[i]|=v)}
 return {n,bad:edits.filter(([j,d])=>j-g-1<u.length&&u[j-g-1]!==0?!(u[j-g-1]&d):false)};
}
// Exact active-choice count at these prefix endpoints. Later choices are untested.
function oneExact(h){let u=[],n=0;for(let q of joint(h,lag)){n++;q.m.forEach((v,i)=>u[i]=(u[i]||0)|v)}
 return {n,bad:edits.filter(([j,d])=>j-g-1<u.length&&!(u[j-g-1]&d))}}
let summary=[1204,1163,1162,1090,1089].map(h=>[h,oneExact(h)]);
let universal=0,w=null;for(let q of joint(1089,lag))if(q.L.join()==='25,8,32'&&q.m.every((v,i)=>D[i].every(d=>d&v))){universal++;w??=q.R}
let A=[...joint(1090,lag)].map(q=>q.m),S=edits.map(()=>new Uint32Array(Math.ceil(A.length/32)));
for(let i=0;i<A.length;i++)for(let j=0;j<edits.length;j++){let[b,d]=edits[j];if((A[i][b-g-1]??7)&d)S[j][i>>5]|=1<<(i&31)}
let n=0,sol=[];for(let i=0;i<edits.length;i++)for(let j=i+1;j<edits.length;j++){
 let E=[edits[i],edits[j]];if(E[0][0]===E[1][0]||!G.every(x=>x.some(q=>E.every(([b,d])=>q.M[b-g-1]&d))))continue;n++;
 if(!S[i].some((x,k)=>x&S[j][k]))sol.push(E)
}
console.log('unequal',JSON.stringify({pair:G.map(x=>x.length),edits:edits.length,summary,universal,w,n,sol}));
if(edits.length!==66||n!==2042||universal!==1260||sol.length!==2||JSON.stringify(sol)!=='[[[16,1],[18,1]],[[16,3],[18,1]]]')throw Error('census');

```

Three archive lenses: [simplex–cuboid inclusion-exclusion](https://github.com/eliottcassidy2000/math/commit/7e23bf5a537a8cf8f2d0079bbb74b1c0234213b1) treats a whole box as more than a pooled list of pieces; [lambda-deck Hamilton ambiguity](https://github.com/eliottcassidy2000/math/commit/62be2508392f457c9ab8eb75c0dbfa6f5f6ba94c) distinguishes disjointness geometry from pair counts; [reversible metagraph walk](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc) keeps two endpoints of a switch under the same edge weight. These are inspiration, not proof transfers.
