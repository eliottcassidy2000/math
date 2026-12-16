# The 166-row thirteen-wheel bank has two distinct mixing barriers

In the synthetic two-witness crown compiler, take [Brouwer's published 166-support bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) on thirteen physical labels, of weight six. The general capacity is still between 166 and [198](https://github.com/eliottcassidy2000/math/blob/ce95dd63782a9aac6ab9ff0d908c3416f0130830/research/gilbreath-thirteen-wheel-capacity-198-named-cross-deficit.md). This note excludes two construction routes on the **fixed** published bank, not all thirteen-label configurations.

## Mixing the bank with its exact complement cannot help, even globally

Take a left copy of the bank and a right copy whose supports are complemented. Each side is separately legal. The cross-conflict graph joins left \(X\) to the right copy of \(Y\) exactly when \(|X\cap Y|\le1\): one directed difference is \(|X\cap Y|\) and the other is \(1+|X\cap Y|\). The graph has 1,956 edges and the replay constructs a perfect matching.

A bank of 166 in this union must choose exactly one from each matched pair. Contract the pairs, directing each remaining cross-conflict from the pair holding its left endpoint to the pair holding its right endpoint. Selecting a left support forces selection of the left side of every out-neighbor. The contraction is strongly connected (the replay checks one forward and one backward traversal), so the only size-166 banks in the union are the **two unmixed sides**. Even one nontrivial mixed optimum must change the original coordinate alignment or leave this union.

## Genuinely mixed exchanges of up to eleven original rows lose at least five

Allow any new valid mask on the same thirteen labels, not just a mask in the complemented bank. Require at least one newly added mask of weight other than six, and delete at most eleven original rows. Then the resulting bank has at most **161** rows.

For each new mask \(X\), calculate its exact conflict set \(D(X)\) among the 166 original rows. If \(X\) is an actual member of an exchange, its conflicts are deleted. Name one non-six \(X\), and work modulo \(D(X)\). A possible exchange deletes the union of the conflict sets of its inserted masks, plus possibly gratuitous deletions. Dropping gratuitous deletions only helps. Therefore test the union closure of conflict sets of masks compatible with \(X\), subject to the same eleven-deletion cap. At each union, even counting *all* eligible masks compatible with \(X\), regardless of their conflicts with each other, gives at most \(\#\text{deletions}-5\) new masks including \(X\). The exact closure visits 13,213 states, and covers all 415 possible named non-six masks with at most eleven conflicts.

This conclusion does not rule out a larger all-six exchange, a mixed exchange deleting twelve or more rows, or a different seed bank with no overlap constraint. It provides a local lower-frontier boundary complementary to the global shadow bounds.

## Replay

Save the plain-text [published bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) locally, and run this script with that filename as its first argument. Inputs are public research data, and the solver uses only integer masks.

```js

const pc=new Uint8Array(8192);
for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
const compatible=(x,y)=>pc[x&~y]>=2&&pc[y&~x]>=2;
const lines=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\\r?\\n/);
const raw=lines.map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x)).join("");
const A=raw.match(/.{4}/g).map(x=>parseInt(x,16)), H=new Set(A);
if(A.length!==166||H.size!==166||A.some(x=>pc[x]!==6||
  A.some(y=>x!==y&&!compatible(x,y))))throw Error("source bank");

const E=A.map(a=>A.flatMap((b,j)=>pc[a&b]<=1?[j]:[]));
const M=new Int16Array(166).fill(-1);
function aug(i,S){for(const j of E[i])if(!S[j]){
 S[j]=1;
 if(M[j]<0||aug(M[j],S)){M[j]=i;return true;}
}return false;}
for(let i=0;i<166;i++)if(!aug(i,new Uint8Array(166)))throw Error("matching");
const G=E.map(L=>L.map(j=>M[j])), V=E.map(()=>[]);
G.forEach((L,i)=>L.forEach(j=>V[j].push(i)));
function reach(G){const W=[0],S=new Set(W);for(let i=0;i<W.length;i++)for(const j of G[W[i]])
 if(!S.has(j)){S.add(j);W.push(j);}return W.length;}
if(E.reduce((s,v)=>s+v.length,0)!==1956||reach(G)!==166||reach(V)!==166)
 throw Error("cross contraction");

const bit=A.map((_,i)=>1n<<BigInt(i));
const C=[];
for(let x=0;x<8192;x++) if(!H.has(x)&&pc[x]>=2&&pc[x]<=11){
 let D=0n,d=0;
 for(let i=0;i<166;i++)if(!compatible(x,A[i])){D|=bit[i];d++;}
 if(d<=11)C.push([x,D,d]);
}
function size(x){let n=0;for(;x;x&=x-1n)n++;return n;}
let anchors=0,total=0,best=-Infinity;
for(const [x,D,d] of C)if(pc[x]!==6){
 anchors++;
 const L=C.filter(([y])=>compatible(x,y)).map(([y,M])=>[y,M&~D]).filter(([y,M])=>d+size(M)<=11);
 const Q=[0n],S=new Set(Q);
 for(let i=0;i<Q.length;i++){
  const P=Q[i],cost=d+size(P);let a=1;
  total++;
  for(const [y,M] of L){
   const r=M&~P;
   if(r===0n)a++;
   else if(cost+size(r)<=11&&!S.has(M|P)){S.add(M|P);Q.push(M|P);}
  }
  best=Math.max(best,a-cost);
 }
}
if(anchors!==415||total!==13213||best!==-5)throw Error([anchors,total,best]);
console.log({matching:166,anchors,total,best});

```
