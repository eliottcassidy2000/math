# Binary cap-two voltage traps: the Petersen cone and an exact quadratic Fourier system

This starts from [Littlewood's ten-direction parity bank](https://github.com/eliottcassidy2000/math/commit/cbb5be740a1aa7a81b14044d5c7277d7f4f5cccb). All statements concern the fixed 81-point affine-polar base and binary covers, not unrestricted Erdős #600.

## The exact local ideal through degree two

For a nonedge with six two-step returns, select any one reference return. XOR all six return bits with the reference bit and drop the resulting zero slot. The remaining five bits y_1,...,y_5 do not change under a gauge change. They have weight either zero (all returns agree), or three (a 3+3 split) precisely when there is **no eligible insertion** over this gap. Every other weight yields a class of multiplicity one or two.

Put q=sum_i y_i in F_2. The trap condition is equivalent to the following quadratics in the Boolean ring:
```
y_i(q+y_i)=0  (i=1,2,3,4),     sum_(i<j) y_i y_j + q=0 .
```
The omitted fifth equation is the sum of the first four, since each unordered cross product occurs twice in the sum of all five. If q=0 the first equations force all y_i=0 (including the omitted one). If q=1, the only odd weights are 1,3,5; the last equation holds exactly at weight 3. All five relations are independent as Boolean multilinear polynomials: the first four are independent star cuts of the complete graph on the five variables, and only the last one has a linear term. The evaluation map from all 16 constant/linear/quadratic monomials to the eleven allowed words has rank eleven by the included finite check. Thus these five rows are the entire local space of quadratic consequences, not just a necessary subset.

## Six charts give six exact Petersen graphs on the same ten nonzero states

A balanced return is an unordered split of six named routes into two triples. There are ten such splits. At a chosen reference route r keep the other two route labels on the same side. This bijects the ten splits with duads on the five remaining routes. Declare two splits adjacent in this chart when their two duads are disjoint. Its graph is literally KG(5,2), the Petersen graph. The zero state sits separately from these ten balanced states.

Two distinct splits intersect in four cells of sizes 1,2,2,1. A chart makes them adjacent exactly when its anchor belongs to a singleton cell. There are exactly two such anchors; equivalently, their transposition is the unique swap taking one split to the other. For two fixed distinct anchors r,s the common chart edges are the three pairs of complementary duads on the four remaining labels, with r,s on opposite sides. Thus the six Petersen charts double-cover the edges of K10, with each pair of charts sharing a 3-edge matching. The disjointness relation requires the reference mark: the unmarked S6 action is transitive on pairs of distinct splits, so it cannot single out one Petersen chart.

## Fourier-block certificate and its exact limit

Use the known 460-coordinate binary voltage space modulo gauge. Over F4 its 80 nonzero translation frequencies have coordinate counts 8 at twenty frequencies and 5 at sixty frequencies. Each local relation above is expanded over F4 in translation modes. A product of two distinct Fourier coordinates of frequencies b,c belongs to b+c, while the square of coordinate (b,i) is the conjugate coordinate (−b,i), an exact *linear* Boolean reduction. Thus all possible linear consequences of constant-coefficient combination of local degree-two equations are visible in the separate block ranks.

The exact replay gives:
```
frequency type    number     product columns   linear columns   rank  pure linear rank
zero                  1           1390               0          130          0
8-coordinate         20           1273               8          150          0
5-coordinate         60           1312               5          150          0
```
In particular there are 12,130 independent degree-two equations on the binary chart. No nonzero pure linear constraint is obtained by taking constant-coefficient combinations of all these local quadratics. One must use higher products, a nonlinear compatibility argument between Petersen states, or another restriction. This does **not** assert a binary trap exists.

## Replay (native JavaScript)

```js
const rankEval=()=>{
 const S=[0,...Array.from({length:31},(_,i)=>i+1).filter(x=>x.toString(2).replace(/0/g,"").length===3)];
 const mons=[0,...Array.from({length:31},(_,i)=>i+1).filter(x=>x.toString(2).replace(/0/g,"").length<=2)];
 const basis=new Map();
 for(const s of S){let n=mons.reduce((z,m,i)=>z+((s&m)===m?2**i:0),0);while(n){let p=n&-n;if(basis.has(p))n^=basis.get(p);else{basis.set(p,n);break;}}}
 return basis.size;
};
if(rankEval()!==11)throw Error("local rank");
const run=()=>{

const mod=x=>(x%3+3)%3,id=Array.from({length:81},(_,i)=>i),V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)),ix=a=>a.reduce((s,x,j)=>s+mod(x)*3**j,0);
const plus=(a,b)=>ix(V[a].map((x,j)=>x+V[b][j])),neg=a=>ix(V[a].map(x=>-x)),sub=(a,b)=>plus(a,neg(b)),dot=(a,b)=>mod(V[a].reduce((t,x,j)=>t+x*V[b][j],0));
const Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const U=id.filter(i=>i&&Q(V[i])===0&&i<neg(i)),W=id.filter(i=>Q(V[i])&&i<neg(i)),sing=id.filter(i=>i&&Q(V[i])===0);
const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],chr=(a,b)=>[1,2,3][dot(a,b)];
const VRS=[];for(let a of id)if(a){const us=U.filter(u=>dot(a,u)!==0).slice(1);for(let u of us)VRS.push({a,u});}
const V0=VRS.length; if(V0!==460)throw Error("vars "+V0);
const gates=W.map(w=>{const R=sing.filter(s=>sing.includes(sub(w,s)));if(R.length!==6)throw Error("routes");
 const H=R.map(s=>VRS.map(({a,u})=>{const t=sub(w,s);function g(v){return v===u?1:neg(v)===u?chr(a,v):0;}return g(s)^mul[chr(a,s)][g(t)];}));
 const L=VRS.map((_,j)=>H.slice(1).map(v=>v[j]^H[0][j]));
 const P=L.map(z=>z.reduce((t,x)=>t^x,0));
 const D=L.map(x=>{let s=0;for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)s^=mul[x[a]][x[b]];return s;});
 return {L,P,D};});
const grp=id.map(a=>VRS.map((v,j)=>v.a===a?j:-1).filter(j=>j>=0));
const results=[];
for(const a of id){
 const quad=[];for(let b of id){let c=sub(a,b);if(c<b)continue;for(let i of grp[b])for(let j of grp[c])if(b<c||i<j)quad.push([i,j]);}
 const lin=grp[a]; const opp=grp[neg(a)];if(lin.length!==opp.length)throw Error("conjugates");
 const MASK=Array.from({length:quad.length+lin.length},(_,i)=>1n<<BigInt(i)), ld=1n<<BigInt(quad.length), piv=new Map();
 function ins(u,v){while(u|v){let s=u|v,p=s&(-s);let c=(u&p?1:0)^(v&p?2:0); if(c===2)[u,v]=[u^v,u];else if(c===3)[u,v]=[v,u^v];const z=piv.get(p);if(z){u^=z[0];v^=z[1];}else{piv.set(p,[u,v]);return;}}}
 for(const {L,P,D} of gates){const u=[0n,0n,0n,0n,0n],v=u.slice();
 const add=(k,j,x)=>{if(x&1)u[k]|=MASK[j];if(x&2)v[k]|=MASK[j];};
 for(let j=0;j<quad.length;j++){const [x,y]=quad[j],l=L[x],r=L[y];let s=mul[P[x]][P[y]];
 for(let t=0;t<5;t++){s^=mul[l[t]][r[t]];if(t<4)add(t,j,mul[l[t]][P[y]]^mul[r[t]][P[x]]);}
 add(4,j,s);}
 for(let j=0;j<lin.length;j++){const x=opp[j];for(let t=0;t<4;t++)add(t,quad.length+j,mul[L[x][t]][P[x]^L[x][t]]);add(4,quad.length+j,D[x]^P[lin[j]]);}
 for(let k=0;k<5;k++)ins(u[k],v[k]);
 }
 results.push([a,quad.length,lin.length,piv.size,[...piv.keys()].filter(x=>x>=ld).length]);
}
return results;
};
const hist={};
for(const row of run()){const k=row.slice(1).join(",");hist[k]=(hist[k]??0)+1;}
console.log(hist);
```
