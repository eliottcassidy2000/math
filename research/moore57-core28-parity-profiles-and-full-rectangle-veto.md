# A 28-cell Moore negative core has fixed degrees and cannot fill the heavy rectangle

This continues the [conditional exclusion of 27 cells](https://github.com/eliottcassidy2000/math/blob/e41a5be158a084934c2071361b6c2becbb1b951b/research/moore57-397-coclique-excludes-all-27-cell-negative-cores.md). Assume a hypothetical 397-coclique in the edge grid of a degree-57 Moore graph, and exactly 28 nine-contact cells. The [heavy-line profiles](https://github.com/eliottcassidy2000/math/blob/a334e7b4a92970a0fbfb3e60251c78fb3ec85a66/research/ramanujan_moore57_grid397_row_column_defect_rigidity.md) leave five heavy lines per axis at this core size. As before, two sites on one line may not be connected by a one- or two-step route inside the core.

## Exact degrees and a wing-only radius budget

An interior site shares its two lines with at least eight other sites, leaving at most 19 permissible distance-one or -two targets. Each neighbor contributes at least four distinct targets, including itself; thus the degree is exactly four. A site outside one heavy strip (a wing) has at least four line-mates, so at most 23 targets and degree exactly five. A site outside both strips (a corner) has degree exactly six, since seven neighbors would contribute 28 targets but only 27 other sites exist. These are exact, not just degree minima from the defect equation.

Once the graph on wings and corners is fixed, the number of targets left unreachable from an exterior site v is exactly
```
27 − (# line-mates of v) − 4 deg(v)
   − (# wing neighbors of v) − 2·(# corner neighbors of v)
```
among its permissible sites. A negative number rejects that wing graph before assigning interior edges. This is the 28-site analogue of the [four-wing-ball test at 27](https://github.com/eliottcassidy2000/math/blob/f4c512004e18874f07c4a5699031954a9d2483bb/research/gauss-moore57-core27-two-hole-four-wing-ball-veto.md).

Let h be the number of holes in the 5×5 heavy rectangle, a,b the site counts outside the heavy row and column strips, and c the number outside both. Then a+b−c=3+h, with a,b≤3 because each heavy strip must contain at least 25 sites. The sum of core degrees is 112+a+b, so a+b is even. Thus a+b=4 or 6. The a+b=6,h=0 case would be three corners and no wings. Each corner needs at least one other corner neighbor because it can meet at most five of the 25 interior sites. A triangle is forbidden, and a path center would need at least 4·6+2+2=28 distinct targets. Therefore the possible triples (h,a+b,c) after also excluding the remainder of h=0 below are
```
(1,4,0), (1,6,2), (2,6,1), (3,6,0).
```
These are necessary arithmetic profiles, not existence claims.

## The remaining full rectangle fails

At h=0 and a+b=4 there is one corner x and two single-axis wings. The split (a,b)=(1,3) or (3,1) leaves x with only five other occupied lines on one axis, so x could not have degree six. Thus a=b=2, one wing y outside the row strip and one z outside the column strip. Their exterior coordinates must differ from x on their respective axes. The corner x must have a neighbor in every other line, hence must meet y,z, and four interior neighbors X. It cannot meet the native heavy column of y or heavy row of z: the shared-line pair would have a forbidden route through x. Normalize the four X sites to the diagonal of the inner 4×4. Call the two wings' inward banks Y and Z. The three banks are disjoint by girth.

The intersection p of the native row of z and the native column of y cannot lie in any bank. Remove p temporarily, leaving the same coordinate layout as the [27-cell corner-middle chart](https://github.com/eliottcassidy2000/math/blob/938ca2715a2331cd99d088c1ef6da364c9833ed9/research/moore57-27-negative-core-one-hole-excluded.md). The balls of y and z each cover exactly 22 sites, which exhausts their permissible destinations; p is forbidden to both, so their named requirements are unchanged. The corner x, however, can omit one of its 27 possible destinations. Among the 12 leftover W sites of the reduced chart, at most one may therefore lack a neighbor in X. This is strictly weaker than requiring all 12, so it needs its own check.

Try all 12 possibilities for the optional omitted site for each of the 896 admissible disjoint bank pairs. No assignment survives the required edges, in 59,584 finite search nodes; there is no need to restore p or assign W–W edges. This eliminates the full 28-cell rectangle. It does not eliminate the one-, two-, or three-hole cases.

## Standalone exact replay

```js
const Q=Array.from({length:25},(_,i)=>i).filter(i=>i);
const C=Q.map(i=>[i/5|0,i%5]).concat([[5,5],[6,0],[0,6]]), n=C.length;
const idx=(r,c)=>C.findIndex(([a,b])=>a===r&&b===c);
const X=[1,2,3,4].map(i=>idx(i,i));
const mask=a=>a.reduce((s,x)=>s|(1<<x),0), range=k=>Array.from({length:k},(_,i)=>i);
const diff=(a,b)=>C[a][0]!==C[b][0]&&C[a][1]!==C[b][1];
function trans(axis){
 const ans=[];
 function rec(d,V){if(d===5){ans.push(V.slice());return;}
 for(let a=0;a<5;a++){const w=axis?idx(d,a):idx(a,d);
  if(!X.includes(w)&&V.every(v=>diff(v,w)))rec(d+1,[...V,w]);}
 }
 rec(1,[]);return ans;
}
const YY=trans(0), ZZ=trans(1);
let inputs=0,rootOK=0,nodes=0,witness=null,memo={};
function solve(Y,Z){
const W=range(24).filter(i=>!X.includes(i)&&!Y.includes(i)&&!Z.includes(i));
const adj=range(n).map(()=>0), Deg=range(n).map(()=>0);
const bank=range(n).map(i=>X.includes(i)||Y.includes(i)||Z.includes(i));
const noLine=range(n).map(i=>mask(range(n).filter(j=>!diff(i,j))));
function put(i,j){adj[i]^=1<<j;adj[j]^=1<<i;const d=adj[i]>>j&1?1:-1;Deg[i]+=d;Deg[j]+=d;}
function can(i,j){if((noLine[i]>>j&1)||(adj[i]>>j&1)||(bank[i]&&Deg[i]>=4)||(bank[j]&&Deg[j]>=4))return false;
 if((adj[i]&adj[j])||(adj[i]&noLine[j])||(adj[j]&noLine[i]))return false;
 for(let q=adj[i];q;q&=q-1){let k=31-Math.clz32(q&-q);if(adj[k]&adj[j])return false;}
 return true;
}
put(24,25);put(24,26);
for(const [h,B] of [[24,X],[25,Y],[26,Z]])for(const i of B){if(!can(h,i))return false;put(h,i);}
rootOK++;
const req=[];
for(const w of W){if(C[w][1]!==0)req.push([w,Y]);if(C[w][0]!==0)req.push([w,Z]);}
for(const y of Y)if(C[y][0]!==0)req.push([y,Z]);
for(const z of Z)if(C[z][1]!==0)req.push([z,Y]);
let bm=[];
function rec(depth){nodes++;
 let best=null,origin;
 for(const [i,B,M] of bm)if(!(adj[i]&M)){
  const op=B.filter(j=>can(i,j));
  if(!op.length)return false;
  if(!best||op.length<best.length){best=op;origin=i;}
 }
 if(!best){witness={Y,Z,W,edges:adj.slice(),Deg:Deg.slice()};return true;}
 for(const j of best){put(origin,j);if(rec(depth+1))return true;put(origin,j);}
 return false;
}
for(const skip of W){bm=req.concat(W.filter(w=>w!==skip).map(w=>[w,X])).map(([i,B])=>[i,B,mask(B)]);if(rec(0))return true;}return false;
}
outer:for(const Y of YY)for(const Z of ZZ){if(Y.some(y=>Z.includes(y)))continue;if(Y.filter(y=>C[y][0]===0).length!==Z.filter(z=>C[z][1]===0).length)continue;inputs++;if(solve(Y,Z))break outer;}
if(YY.length!==53||ZZ.length!==53||inputs!==896||rootOK!==896||nodes!==59584||witness)throw Error("unexpected count");console.log({inputs,nodes,witness});
```
