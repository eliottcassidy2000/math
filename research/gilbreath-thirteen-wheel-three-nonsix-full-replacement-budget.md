# Exact full replacement cost when the crown exchange inserts at least three non-six rows

For Brouwer's fixed 166-support thirteen-wheel bank, with at least three non-six insertions and at most twenty deletions, the largest resulting bank has **152** rows. With at most nineteen deletions the largest is **150**. The existing [non-six-only census](https://github.com/eliottcassidy2000/math/blob/efa726a6996f033d3f076e94cf41f8c0db377fc6/research/gilbreath-thirteen-wheel-non-six-insertion-frontier-through-twenty.md) supplied the anchor triples. This result prices all additional weight-six insertions simultaneously. It does not affect exchanges with fewer than three non-six rows or the unrestricted 166–198 bracket.

At nineteen deletions there are four anchor triples. None permits even one compatible new six-row with all its conflicts covered. At twenty, the three non-six masks \((7016,6938,6478)\) permit **three** additional six-rows \((1866,2762,2883)\). Retain the 146 originals outside the anchor triple's deletion union. All six inserts are pairwise compatible and add no other necessary deletions, so the witness has 152 rows.

## Exhaustion

For each compatible non-six triple, compute its original deletion union \(D\). There are four at \(|D|=19\), 58 at 20, and none at smaller sizes. No fourth compatible non-six row fits within 20. Thus only weight-six additions remain to price. If \(|D|=19\), the sole extra deletion may be any one original outside \(D\), even if it is unused. If \(|D|=20\) no extra is available. Among new six-rows compatible with the anchors, retain only those whose entire original-conflict set is in this same union. For a six-row this has a shadow interpretation: every five-subset already owned by an original must have its owner deleted. Those owners are unambiguous because distinct originals have no shared five-subset. Finally choose a maximum compatible clique among the retained rows. The exact histogram counts **named triple/deletion-set pairs**; a physical deletion set can appear more than once.

| Original deletions | 0 compatible six additions | 1 | 2 | 3 |
| --- | ---: | ---: | ---: | ---: |
| 19 | 4 | 0 | 0 | 0 |
| 20 | 615 | 25 | 5 | 1 |

## Replay

Supply a local copy of the [published source bank](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) as the sole argument to this Node.js script. This implementation regenerates the anchor graph rather than using the unavailable replay function in the preceding note.

```js

const raw=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\r?\n/)
 .map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x)).join("");
const A=raw.match(/.{4}/g).map(x=>parseInt(x,16)), seed=new Set(A);
const pc=new Uint8Array(8192);for(let i=1;i<8192;i++)pc[i]=pc[i>>1]+(i&1);
const ok=(x,y)=>pc[x&~y]>=2&&pc[y&~x]>=2;
if(A.length!==166||seed.size!==166||A.some(x=>pc[x]!==6||A.some(y=>x!==y&&!ok(x,y))))throw Error("input");
const bits=A.map((_,i)=>1n<<BigInt(i)), U=[],V=[];
const wt=t=>{let n=0;for(;t;t&=t-1n)n++;return n;};
for(let x=0;x<8192;x++)if(!seed.has(x)&&pc[x]>=2&&pc[x]<=11){
 let D=0n;for(let j=0;j<A.length;j++)if(!ok(x,A[j]))D|=bits[j];
 if(wt(D)<=20)(pc[x]===6?U:V).push([x,D]);
}
const G=V.map(()=>[]),T=[];
for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if(ok(V[i][0],V[j][0])&&wt(V[i][1]|V[j][1])<=20)G[i].push(j);
const P=G.map(L=>new Set(L));
for(let i=0;i<V.length;i++)for(const j of G[i])for(const k of G[j])if(P[i].has(k)){
 const D=V[i][1]|V[j][1]|V[k][1],h=wt(D);
 if(h<=20)T.push([h,D,[V[i][0],V[j][0],V[k][0]]]);
}
if(T.length!==62||G.reduce((s,L)=>s+L.length,0)!==73207)throw Error("anchor census");
const H={},best={};
for(const [h,D,X] of T){
 if(V.some(([x,M])=>X.every(y=>ok(x,y))&&wt(D|M)<=20))throw Error("four anchors");
 const L=U.filter(([x])=>X.every(y=>ok(x,y))).map(([x,M])=>[x,M&~D]).filter(([x,M])=>wt(M)<=20-h);
 for(const e of h===19?[0n,...bits.filter(a=>!(a&D))]:[0n]){
  const C=L.filter(([x,Z])=>!(Z&~e)).map(([x])=>x);let K=[];
  function go(C,P){
   if(P.length>K.length)K=P;
   for(let i=0;i<C.length&&C.length-i+P.length>K.length;i++)go(C.slice(i+1).filter(x=>ok(x,C[i])),P.concat(C[i]));
  }
  go(C,[]);
  const k=h+Number(e!==0n), total=166-k+3+K.length, key=[k,K.length];
  H[key]=(H[key]??0)+1;
  if(!best[k]||total>best[k][0])best[k]=[total,X,K];
 }
}
if(H["19,0"]!==4||H["20,0"]!==615||H["20,1"]!==25||H["20,2"]!==5||H["20,3"]!==1||
 Object.keys(H).length!==5||best[19][0]!==150||best[20][0]!==152)throw Error(H);
console.log({H,best});

```

## Extend to 21 and 22 by closing actual deletion unions

With at least three non-six insertions, the maximum resulting bank is **153** with either at most 21 or at most 22 deletions. At budget 21 one can keep 145 originals and add eight rows. At 22 one can keep 144 originals and add nine, but cannot exceed the same total.

| Deletions | Anchor triple | Other insertions in an attaining witness |
| --- | --- | --- |
| 21 | 7016, 6938, 6478 | 1866, 2762, 2883, 4406, 6562 |
| 22 | 6325, 5429, 5308 | 1175, 1253, 1713, 6684, 7252, 7448 |

For the upper bound do not assume that three is the maximum number of non-six rows at these larger budgets. Anchor **any** three, and permit candidates of *every* weight compatible with them. The number of anchor triples with necessary deletion budgets 19,20,21,22 is respectively \(4,58,517,3232\). For each triple, build the union closure of the remaining candidates' original-conflict sets modulo the anchor union. It suffices to test these sets: removing an original not in any selected conflict set only worsens a competitor. At each union, optimize the actual compatible clique in the newly freed candidate list. There are 11,631 anchored union states, retaining multiplicity when distinct triples yield the same union. The result prices any fourth or later non-six insert just like any other candidate.

For replay use the definitions above through `const bits=...`, set the first conflict and pair and triple budgets to 22 rather than 20, and replace the remaining section from the old anchor census onward:

```js

if(T.length!==3811||G.reduce((s,x)=>s+x.length,0)!==354636)throw Error("anchor census");
const W=[...U,...V],B={},hist={};let states=0;
for(const [n,b,X] of T){
 hist[n]=(hist[n]??0)+1;
 const L=W.filter(([x])=>X.every(y=>ok(x,y))).map(([x,d])=>[x,d&~b]).filter(([x,d])=>wt(d)+n<=22);
 const Q=[0n],seen=new Set(Q);
 for(let i=0;i<Q.length;i++){
  states++;
  const D=Q[i],h=n+wt(D),Y=[];
  for(const [x,d] of L){
   const z=d&~D;
   if(!z)Y.push(x);
   else if(h+wt(z)<=22&&!seen.has(d|D)){seen.add(d|D);Q.push(d|D);}
  }
  let K=[];
  function go(C,P){
   if(P.length>K.length)K=P;
   for(let j=0;j<C.length&&C.length-j+P.length>K.length;j++)
    go(C.slice(j+1).filter(x=>ok(x,C[j])),P.concat(C[j]));
  }
  go(Y,[]);
  const p=166-h+3+K.length;
  if(!B[h]||p>B[h][0])B[h]=[p,X,K];
 }
}
if(String(Object.values(hist))!=="4,58,517,3232"||states!==11631||
   String(Object.values(B).map(x=>x[0]))!=="150,152,153,153")throw Error({hist,states,B});
console.log({hist,states,B});

```
