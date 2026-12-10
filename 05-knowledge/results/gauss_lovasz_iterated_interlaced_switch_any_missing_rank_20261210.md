# Interlaced switches fill arbitrarily many missing Hamilton directions (2026-12-10)

**Proved and exactly replayed.** For every \(r\ge3\) there is a binary cyclic-layer digraph on
\[
 4(r+1)3^r
\]
vertices with deck \(\mathbb F_2^2\times\mathbb F_3^r\), zero hidden span over its binary quotient, and a forward Hamilton cycle. Thus the number of missing directions in this family is unbounded. This iterates the [third-direction interlaced switch](https://github.com/eliottcassidy2000/math/commit/65cbaec1b4f94b882e61ce6ce78c13d8d1ccfa85) on [Cauchy's compatible-tour base](https://github.com/eliottcassidy2000/math/commit/8e985fa75dcaa8b9598808a88cbb70765662d7dd); it is not a new assertion about unrestricted Lovász.

## The closed induction

Maintain a Hamilton cycle and four tails, in one layer, forming two pairs \((a,a'),(b,b')\). Each pair differs by the same fixed nonzero binary translation \(\delta\), and its two vertices agree on all present ternary deck coordinates. The cyclic order of the tails is \(a,b,a',b'\), after harmless renaming. We need not specify any choice of their current outgoing band.

Insert a duplicate layer immediately after the layer of the four tails. In the new delay band, the base edge keeps all deck labels unchanged and the alternate edge adds \(\delta\) to just the binary label. Move the original outgoing band to the duplicate layer. Using only base edges of the delay band stretches the current Hamilton cycle without changing its order at the old layer. Switch both exchange pairs in the delay band. The two transpositions preserve Hamiltonicity by interlacing, and change the order of these tails to \(a,b',a',b\). This follows by tracing the four successor segments from the original cut points.

Now add one new ternary coordinate. Give increment one only to alternative edges of the delay band, and zero to every other band label in the added coordinate. The current projected cycle uses exactly four such edges, one after each marked tail. Its drift is consequently \(4=1\) in \(\mathbb F_3\). Three repeats lift to a Hamilton cycle.

Crucially, the marked pairs can be handed to the next stage. Start a projected traversal at \(a\); the increments already accumulated on reaching \(a,b',a',b\) are respectively \(0,1,2,3\), reduced mod 3 as needed. On traversal \(j\), add \(4j\). Choose \(a,b'\) on traversal 0 and \(a',b\) on traversal \(j\) with \(4j+2=0\), namely \(j=1\) in \(\mathbb F_3\). Then \(a\) and \(a'\) have the same new label, and \(b'\) and \(b\) also have the same new label because \(4j+3=1\). Their binary translations remain \(\delta\), and they remain interlaced: the first two occur in traversal 0, the second two in traversal \(j\), in the same internal order. This closes the induction. This step works over any odd prime deck coordinate given a seed; only the exhibited seed here is ternary.

Every new band has nonzero binary difference \(\delta\). Existing band differences were already nonzero on the binary quotient. Therefore no band gives a hidden switch in the sense of the original projection, at any stage. Each stage adds one layer and multiplies the ternary deck by three.

## Seed and exact replay

In the 432-vertex seed, use \((297,216)\) and \((298,217)\) as the next pairs, where a vertex is encoded as \(27q+z\) for its original binary quotient vertex \(q\) and three-trit label \(z\). They are interlaced, and each pair differs by binary XOR 3 while agreeing on the three ternary coordinates. The layer count starts at four. The replay reconstructs that published seed and independently checks the selected pairs and the lifted cycle at each stage. It gives 1,620, 5,832, and 20,412 vertices for missing ranks 4, 5, and 6.

A single-tour lift cannot explain this family, and there is no need to exceed the fixed-closing-band affine-line bound on compatible returns: the extra directions come from post-tour exchanges, not from claiming additional compatible returns in the same chart.

```js
const Q=4,p=3,labels=9,points=16*labels,base=[0,0,0,2],diff=[2,1,3,1],marks=[0,3,0,3,0,0,1,2];
const orders=[[0,6,10,14,1,5,8,12,2,4,9,13,3,7,11,15],[0,6,10,13,3,7,11,15,1,5,8,12,2,4,9,14]];
const pref=[[0,5,6,4],[0,5,3,4],[8,3,3,4],[8,3,3,4]].flat();
const add=(x,y)=>3*((Math.floor(x/3)+Math.floor(y/3))%3)+(x%3+y%3)%3;
const v=(q,x)=>q*labels+x;
function advance(x,t){
 const q=Math.floor(x/labels),z=x%labels,l=q>>2,b=q&3;
 return v(4*((l+1)%4)+(b^base[l]^(t?diff[l]:0)),add(z, marks[2*l+t]));
}
let x=0;const tourSequence=[0,0,1,0,0,1,0,0,1],orig=[];
for(const j of tourSequence){for(const q of orders[j])orig.push(v(q,add(x,pref[q])));x=add(x,3+j);}
if(x!==0||new Set(orig).size!==points)throw Error("orig");
const outgoing=Array(points).fill(0);
orig.forEach((u,i)=>{const w=orig[(i+1)%points];if(advance(u,0)===w)outgoing[u]=0;else if(advance(u,1)===w)outgoing[u]=1;else throw Error("edge")});
const pairs=[];
for(let b=0;b<4;b++)if(b<(b^3))for(let z=0;z<9;z++){
 const u=v(8+b,z),w=v(8+(b^3),z);
 if(outgoing[u]!==outgoing[w])throw Error("wrong band pairing");
 pairs.push([u,w,outgoing[u]]);
}
function getCycle(second){const seq=[],seen=new Set();let u=0;while(!seen.has(u)){seen.add(u);seq.push(u);u=advance(u,second[u]);}return u===0&&seq.length===points?seq:null}
let ntr=0,bad=0, win;
for(let i=0;i<pairs.length;i++)for(let j=i+1;j<pairs.length;j++){
 const t=outgoing.slice();for(const k of [i,j])for(const u of pairs[k].slice(0,2))t[u]^=1;
 const cyc=getCycle(t);if(!cyc)continue;
 ntr++;const sum=cyc.filter(u=>Math.floor(u/labels)>>2===2).reduce((s,u)=>s+t[u],0);
 if(sum%3!==0){bad++;win??={i,j,ps:[pairs[i],pairs[j]],sum,cyc};}
}
if(!win)throw Error("missing");
let seq=[],z=0;
for(let i=0;i<3;i++)for(const u of win.cyc){
 seq.push(3*u+z);if(Math.floor(u/labels)>>2===2){
  let m=outgoing[u];if(win.ps.some(x=>x[0]===u||x[1]===u))m^=1;
  z=(z+m)%3;
 }
}
if(z!==0||new Set(seq).size!==432)throw Error("lift");
console.log({numHamiltonSwitchPairs:ntr,numNonzeroDrift:bad,selected:win.ps,drift:win.sum,lift:seq.length});
function stage(cyc, pairs, q, layers) {
 const layer=Math.floor(pairs[0][0]/(4*q));
 const place=u=>u+(Math.floor(u/(4*q))>layer?4*q:0);
 const L=[];
 for(const u of cyc){const a=place(u);L.push(a);if(Math.floor(u/(4*q))===layer)L.push(a+4*q);}
 const S=Array(L.length);L.forEach((u,i)=>S[u]=L[(i+1)%L.length]);
 for(const [a,b] of pairs){const t=S[a];S[a]=S[b];S[b]=t;}
 const H=[];let x=pairs[0][0];do{H.push(x);x=S[x];if(H.length>L.length)throw Error("broken");}while(x!==pairs[0][0]);
 if(H.length!==L.length)throw Error("split");
 const F=new Set(pairs.flat()), X=new Map([...F].map(u=>[u,[]])), out=[];
 let z=0;
 for(let pass=0;pass<3;pass++)for(const u of H){
  out.push(3*u+z);if(F.has(u)){X.get(u).push(3*u+z);z=(z+1)%3;}
 }
 if(z||new Set(out).size!==3*L.length)throw Error("cover");
 const next=pairs.map(([a,b])=>[X.get(a)[0],X.get(b).find(t=>t%3===X.get(a)[0]%3)]);
 const check=out.filter(u=>next.flat().includes(u)).map(u=>Number(next[1].includes(u)));
 if(check.length!==4||check.some((x,i)=>x===check[(i+1)%4]))throw Error("interlace");
 if(next.some(([x,y])=>Math.floor(x/(3*q))!==(Math.floor(y/(3*q))^3)||x%(3*q)!==y%(3*q)))throw Error("pair");
 return {out,next,q:3*q,layers:layers+1};
}
let Y={out:seq,next:[[297,216],[298,217]],q:27,layers:4};
for(let rank=4;rank<=6;rank++){Y=stage(Y.out,Y.next,Y.q,Y.layers);console.log({rank,size:Y.out.length,next:Y.next,layers:Y.layers});}
```
