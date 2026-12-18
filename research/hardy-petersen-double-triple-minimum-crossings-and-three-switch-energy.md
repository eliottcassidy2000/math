# Three crossings for two Petersen triple repairs: 20 schemes, one coupled switch form

Extend the [nineteen-frame portfolio](https://github.com/eliottcassidy2000/math/blob/9069cc56e7127c755749a5dea6c7fad17/research/cauchy-petersen-nineteen-frames-all-minimal-planar-repairs.md) and the [five genuine triple repairs](https://github.com/eliottcassidy2000/math/blob/b649aaa66099779a7954438293d84d63f384e8ab/research/hardy-petersen-minimal-planar-deletion-sets-and-reliability.md). In this note, a drawing serves a repair if deleting those edges makes the existing drawing plane with the vertices still pinned.

**Exactly 20 labeled three-crossing schemes serve two different genuine triples, and fewer than three crossings cannot do so.** In fact three crossings are necessary even for one genuine triple. Every edge of the triple must participate in a crossing; otherwise deleting the other two would be a planar repair, by definition impossible. In a double-triple frame each crossing involves one edge from each disjoint triple. With three crossings their pairs therefore form a perfect matching on the six named strands.

The permitted independent crossing pairs between the two triples form a six-cycle. One description uses the [Petersen repair graph L(K6)](https://github.com/eliottcassidy2000/math/blob/c178c8b2b45bdf0145d1156782e6cd0938cd4167/research/petersen-planar-repair-graph-is-line-k6.md): each omitted-symbol triple is a perfect matching of the auxiliary K6, different ones are edge-disjoint, and each member of either meets exactly two members of the other. For edges from different original packets, meeting in this new K6 means they are disjoint in the original Petersen and so can cross. The six-cycle has exactly two perfect matchings, giving 10·2 candidate schemes. The straight witness in the replay has a 20-element relabeling orbit, thus realizes all of them. Because Petersen is cubic, the [three-center density theorem](https://arxiv.org/abs/2403.02030) realizes the same strict crossing patterns with rational coordinates and rational edge lengths: place vertices in small successive neighborhoods, paying at most three earlier neighbors, and then clear denominators. This does not require the general [integral drawing preprint](https://hexagonmath.org/pdf/2612.03660v1).

## The three switch energies no longer decouple

Follow the [archived switch model](https://github.com/eliottcassidy2000/abstract-structures/blob/0f6c8dd3ac0b5e2ddde26b1051e2f050c0353434/abstract-concepts/integral-drawing-kuratowski-crossing-flow-resistance.md). Subdivide both strands at every crossing without identifying them. Give every segment unit resistance, independent of its actual geometric length; inject +m_j on the first strand and −m_j on the second strand at crossing j. In the replay's indicated orientations the least real flow energy has matrix
```
(1/351) [ 532  -71   71
          -71  532   71
           71   71  532 ].
```
Reversing the third marked sign gives all off-diagonal entries −71/351, so its eigenvalues are 10/9 on the all-ones direction and 67/39 on the other two. Compare the **decoupled** two-crossing unit-resistor form: adding the third crossing to serve genuine triples introduces coupling already at the real level.

The real optimum is attained integrally precisely when the grounded potential vector is integral. With m=(x,y,z) in the displayed signs, the exact conditions are
```
x=y and z=−x (mod 13);
x=y (mod 3), and z=y+10x (mod 27).
```
These impose index 13²·81=13689, with compatibility quotient Z/39 × Z/351. Indeed the mod-13 equations are independent, and the mod-3 and mod-27 equations are independently surjective by choosing y and then z. The proof solves the split Laplacian by fraction-free elimination and checks each small CRT component. This is not a claim about resistors proportional to the drawing's segment lengths.

## Exact replay

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const P=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))P.push([i,j]);

const W=[[305,490],[664,179],[915,81],[0,0],[113,83],[5,969],[1000,0],[38,-6],[0,1000],[420,299]];
const sub=(a,b)=>a.map((x,i)=>x-b[i]),det=([a,b],[c,d])=>a*d-b*c;
const o=(i,j,k)=>det(sub(W[j],W[i]),sub(W[k],W[i]));
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)if(!o(i,j,k))throw Error("collinear");
const C=[], R=[];
for(let i=0;i<15;i++)for(let j=0;j<i;j++){
 const [a,b]=P[i],[c,d]=P[j];
 if(o(a,b,c)*o(a,b,d)>=0||o(c,d,a)*o(c,d,b)>=0)continue;
 C.push([j,i]);const t=sub(W[b],W[a]),u=sub(W[d],W[c]),q=det(t,u),s=det(sub(W[c],W[a]),u);
 R.push([W[a][0]*q+t[0]*s,W[a][1]*q+t[1]*s,q]);
}
for(let i=0;i<R.length;i++)for(let j=0;j<i;j++)
 if([0,1].every(k=>BigInt(R[i][k])*BigInt(R[j][2])===BigInt(R[j][k])*BigInt(R[i][2])))throw Error("concurrent");
const omitted=P.map(([a,b])=>31^(V[a]|V[b]));
if(C.length!==3||C.flat().length!==new Set(C.flat()).size)throw Error("not three independent crossings");
const parts=[...new Set(C.flat().map(i=>omitted[i]))];
if(parts.length!==2||C.some(([a,b])=>omitted[a]===omitted[b]))throw Error("wrong packet");
const A=new Set;
function f(g){
 if(g.length<5){for(let i=0;i<5;i++)if(!g.includes(i))f([...g,i]);return;}
 const v=V.map(mask=>V.indexOf(g.reduce((a,j,i)=>a|((mask>>i&1)<<j),0)));
 const E=P.map(([a,b])=>P.findIndex(([u,w])=>(u===v[a]&&w===v[b])||(u===v[b]&&w===v[a])));
 A.add(C.map(x=>x.map(y=>E[y]).sort((a,b)=>a-b).join(",")).sort().join(";"));
}
f([]);
if(A.size!==20)throw Error("orbit");

const E=P.filter((_,i)=>!C.flat().includes(i)), L=Array.from({length:16},()=>Array(16).fill(0n));
C.forEach((u,i)=>u.forEach((x,j)=>{const z=10+2*i+j,[a,b]=P[x];E.push([a,z],[z,b]);}));
for(const [a,b] of E){L[a][a]++;L[b][b]++;L[a][b]--;L[b][a]--;}
const H=L.slice(0,15).map((r,i)=>r.slice(0,15).concat(Array.from({length:3},(_,j)=>i===10+2*j?1n:i===11+2*j?-1n:0n)));
let old=1n;
for(let j=0;j<14;j++){
 const z=H[j][j];if(!z)throw Error("pivot");
 for(let i=j+1;i<15;i++){
  for(let k=j+1;k<18;k++){const u=H[i][k]*z-H[i][j]*H[j][k];if(u%old)throw Error("division");H[i][k]=u/old;}
  H[i][j]=0n;
 }
 old=z;
}
const detH=H[14][14], Z=Array.from({length:16},()=>Array(3).fill(0n));
for(let j=0;j<3;j++)for(let i=14;i>=0;i--){
 let x=H[i][15+j]*detH;for(let k=i+1;k<15;k++)x-=H[i][k]*Z[k][j];if(x%H[i][i])throw Error("backsolve");Z[i][j]=x/H[i][i];
}
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
const dd=Z.flat().reduce(gcd,detH), d=detH/dd;
const S=Z.map(r=>r.map(x=>x/dd));
const M=Array.from({length:3},(_,i)=>S[10+2*i].map((x,j)=>x-S[11+2*i][j]));
if(d!==351n||M.map(r=>r.join()).join(";")!=="532,-71,71;-71,532,71;71,71,532")throw Error("Gram");
for(const p of [13n,27n])for(let x=0n;x<p;x++)for(let y=0n;y<p;y++)for(let z=0n;z<p;z++){
 const yes=S.every(([a,b,c])=>(a*x+b*y+c*z)%p===0n);
 const want=p===13n?x===y&&(x+z)%13n===0n:(x-y)%3n===0n&&(z-y-10n*x)%27n===0n;
 if(yes!==want)throw Error("carry");
}
console.log("switch energy and carry checks pass");
```
