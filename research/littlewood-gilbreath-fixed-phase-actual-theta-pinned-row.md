# A 33-form additive lift in the original phase, pinning an actual row

After [the actual fixed-phase order-three board](https://github.com/eliottcassidy2000/math/blob/75a506847482d11d3d875f35aafebe6b40744c71/research/gilbreath-actual-fixed-phase-crown-three-torsion-completed.md), the [pinned-row lift](https://github.com/eliottcassidy2000/math/blob/824e29e21afeb3181aa08052c2833c4b8b87bced/research/littlewood-gilbreath-prime-theta-pinned-top-row-common-translation.md) can now preserve phase 271 at all six roots. Pin the upper roots

    127405557782851, 308138266721941, 128844941881.

These are tapes 3263453436, 3263615436, 3263435436 respectively; the third is the later occurrence in [the earlier complete-phase census](https://github.com/eliottcassidy2000/math/blob/df613ffc25d47f7320f801fc9351b7a1a14112f8/research/gauss-gilbreath-cap-six-full-phase-torsion-and-prime-scan.md). Assign the lower tapes 5423453436, 5423615436, 5423435436 at these roots plus one common shift

    d = 191902411040340 + 353588144099190 n.

Every omitted lower site is forced composite and the 33 required linear forms are admissible. Since d=0 mod 2310, this is an integer additive lift within the original phase **under Dickson**, with three actual prime blocks held fixed. No actual completing n is asserted.

## Guard cost depends on the chosen witnesses

For a pinned row test every legal translation residue p by covering the omissions of the other row. This gives the sharp minimum **prime ceiling**, allowing arbitrary numbers of guards up to that ceiling. The second column below is the minimum number of guards above 5 at that first ceiling. For comparison, the earlier mixed-phase pinned-row certificate had ceiling 47.

| Pinned row, actual roots in column order | Smallest ceiling | Guards above 5 at that ceiling |
|---|---:|---:|
| upper: 127405557782851, 308138266721941, **118168431421** | 53 | 11 |
| upper: 127405557782851, 308138266721941, **128844941881** | 43 | 10 |
| lower: 93181304641, **93592581661**, 328201591681 | 53 | 11 |
| lower: 93181304641, **333129091951**, 328201591681 | 59 | 12 |

| upper: **15188727752161**, 308138266721941, 118168431421 | 53 | 10 |
| upper: **15188727752161**, 308138266721941, 128844941881 | 47 | 9 |

The two additional rows use [Cauchy's earlier indispensable witness](https://github.com/eliottcassidy2000/math/blob/df6b810fe25c3642d68269f9b759fc454676f8c5/research/cauchy-gilbreath-actual-fixed-phase-theta-three-torsion.md). Among these examples the minimum ceiling is 43, whereas the fewest guards **at the respective first ceilings** is nine at 47.

The first two rows differ only in which genuine consecutive-prime occurrence supplies the same upper-right tape. Moving from the earlier occurrence to the later one lowers the ceiling from 53 to 43. The two lower-row copies illustrate the reverse cost change. These are six explicit choices, not a global optimization over all prime witnesses. The winning upper chart pins
```
(p, d mod p) = [[2,0],[3,0],[5,0],[7,0],[11,0],[13,0],[17,0],[19,0],[23,10],[29,12],[31,0],[41,0],[43,0]]
```
and includes every prime ≤33, the primes at which admissibility needs a check: at larger primes not dividing the step, at most 33 parameter residues are forbidden. Each included prime is avoided on the retained sites and divides its guarded omissions. The chosen CRT progression preserves the named phase. Every chart in the replay requires d=0 modulo 2310.

```js
const D=[[[127405557782851,308138266721941,118168431421],["5423453436","5423615436","5423435436"]],[[127405557782851,308138266721941,128844941881],["5423453436","5423615436","5423435436"]],[[93181304641,93592581661,328201591681],["3263453436","3263615436","3263435436"]],[[93181304641,333129091951,328201591681],["3263453436","3263615436","3263435436"]],[[15188727752161,308138266721941,118168431421],["5423453436","5423615436","5423435436"]],[[15188727752161,308138266721941,128844941881],["5423453436","5423615436","5423435436"]]];
const tested=D.map(([XS,WORDS])=>{
const X=XS,words=WORDS;
const T=words.map(g=>{let a=[0];for(let x of g)a.push(a.at(-1)+Number(x)*2);return a;});
const K=T.flatMap((t,j)=>t.map(u=>X[j]+u));
function legal(p,A=K){return Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p));}
const H=T.flatMap((t,j)=>Array.from({length:79},(_,u)=>u).filter(u=>!t.includes(u)).map(u=>X[j]+u)).filter(x=>[2,3,5].every(p=>x%p));
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79];
const bit=i=>1n<<BigInt(i);
const rows=P.flatMap((p,k)=>legal(p).filter(r=>p!==7&&p!==11||r===0).map(r=>[k,r,H.reduce((s,x,i)=>s|((x+r)%p===0?bit(i):0n),0n)]).filter(a=>a[2]));
function minimum(max){
 const C=H.map((_,i)=>rows.filter(a=>P[a[0]]<=max&&(a[2]&bit(i))));
 const seen=new Set();let best=Infinity, solution=[];
 function visit(U,B,A){if(!U){if(A.length<best){best=A.length;solution=A.map(a=>[P[a[0]],a[1]]);}return;}if(A.length>=best-1)return;
 const key=U+":"+B;if(seen.has(key))return;seen.add(key);
 let V=null;for(let i=0;i<H.length;i++)if(U&bit(i)){let L=C[i].filter(a=>!(B&(1<<a[0])));if(!L.length)return;if(!V||L.length<V.length)V=L;}
 for(let a of V)visit(U&~a[2],B|(1<<a[0]),A.concat([a]));}
 visit(bit(H.length)-1n,0,[]);return [best,solution];
}
if(H.length!==33||![2,3,5,7,11].every(p=>legal(p).includes(0)))throw Error("phase");
for(const p of P){const r=minimum(p);if(r[0]<Infinity)return [p,r[0]];}
});
if(JSON.stringify(tested)!=="[[53,11],[43,10],[53,11],[59,12],[53,10],[47,9]]")throw Error("thresholds");
{
 const [XS,WORDS]=D[1];
const X=XS,words=WORDS;
const T=words.map(g=>{let a=[0];for(let x of g)a.push(a.at(-1)+Number(x)*2);return a;});
const K=T.flatMap((t,j)=>t.map(u=>X[j]+u));
function legal(p,A=K){return Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>(x+r)%p));}
const H=T.flatMap((t,j)=>Array.from({length:79},(_,u)=>u).filter(u=>!t.includes(u)).map(u=>X[j]+u)).filter(x=>[2,3,5].every(p=>x%p));
const P=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79];
const bit=i=>1n<<BigInt(i);
const rows=P.flatMap((p,k)=>legal(p).filter(r=>p!==7&&p!==11||r===0).map(r=>[k,r,H.reduce((s,x,i)=>s|((x+r)%p===0?bit(i):0n),0n)]).filter(a=>a[2]));
function minimum(max){
 const C=H.map((_,i)=>rows.filter(a=>P[a[0]]<=max&&(a[2]&bit(i))));
 const seen=new Set();let best=Infinity, solution=[];
 function visit(U,B,A){if(!U){if(A.length<best){best=A.length;solution=A.map(a=>[P[a[0]],a[1]]);}return;}if(A.length>=best-1)return;
 const key=U+":"+B;if(seen.has(key))return;seen.add(key);
 let V=null;for(let i=0;i<H.length;i++)if(U&bit(i)){let L=C[i].filter(a=>!(B&(1<<a[0])));if(!L.length)return;if(!V||L.length<V.length)V=L;}
 for(let a of V)visit(U&~a[2],B|(1<<a[0]),A.concat([a]));}
 visit(bit(H.length)-1n,0,[]);return [best,solution];
}
 const G=[[2,0],[3,0],[5,0],[7,0],[11,0],[13,0],[17,0],[19,0],[23,10],[29,12],[31,0],[41,0],[43,0]],d=191902411040340n,M=353588144099190n;
 if(G.reduce((m,[p])=>m*BigInt(p),1n)!==M||d%2310n||M%2310n)throw Error("step");
 if(G.some(([p,r])=>d%BigInt(p)!==BigInt(r)))throw Error("residues");
 if(K.some(x=>G.some(([p])=>(BigInt(x)+d)%BigInt(p)===0n)))throw Error("retained");
 if(!H.every(x=>G.some(([p])=>(BigInt(x)+d)%BigInt(p)===0n)))throw Error("holes");
}
```
