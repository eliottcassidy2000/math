# All minimum three-phase raw banks for the mod-25 hinge

**Exact on the released Project 11 finite fixture.** Fix native numerical scalar reads in advance. Given separation t after acquisition, recombine readings within each absolute phase and use the resulting consequences of that phase’s membership plane to reject a common digit. The separation must be learned separately; the bank below does not charge for it. The comparison is clean, not an error-correction bound.

For all four separations, **nine raw reads on just three phases are possible**. The only three-phase supports that work at nine reads are **012 and 134**, with exactly **16 and 23** assignments of three-dimensional stored row spaces, respectively. There are therefore 39 such assignments, counting row spaces rather than bases and excluding four- or five-phase nine-read banks. [Weil’s independent nine-read bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b95172c696925e3b9bd4e0d77c3901634bc5e9ba/notes/project11-mod25-hinge-fixed-native-covectors.md) uses four phases.

One minimum bank using 012 is:

| Absolute phase | Native rows (length five, over F₅) |
|---|---|
| 0 | 13003, 00102, 00010 |
| 1 | 10120, 01030, 00001 |
| 2 | 10000, 01002, 00100 |

For each of the 20 starting `(d,t)` classes, the consequences held in these row spaces have pulled-back coefficient rank 2 and augmented rank 3. So they distinguish the affine reference, even though no single nonzero native membership covector works for two separations. [Zero-shared calculation](https://github.com/eliottcassidy2000/math/blob/1b119b3652f9212a5420ce69926a78412173090f/research/project11-hinge-zero-shared-native-covectors.md). There is no claim about terminal Witt elimination.

## Exact counting and why eight cannot work

Let N_(a,t) denote the native membership-normal plane at phase a and let M_(a) denote the stored row space. Exactly the linear consequences in M_(a)∩N_(a,t) are determined as constant on the affine plane by the raw storage. Equivalently, a raw transcript belongs to the set of possible reference transcripts at phase a iff it satisfies all those derived affine equations.

A separation needs a transverse normal at no fewer than three phases: at two phases the full membership planes meet, and every other shared-normal-only constraint is already implied by those full planes. For each phase a and each t the sole common-normal direction can be calculated after pullback and then returned to native coordinates. The census of how much a single two-dimensional stored plane can cover transversely is:

| Phase | Exact three-separation covers |
|---:|---|
| 0 | 124 |
| 1 | 123, 134, 234 |
| 2 | none |
| 3 | 124, 134 |
| 4 | 123, 134, 234 |

There is no four-way cover of dimension two at any phase. To enumerate, take one normalized line from each of two different native normal planes; they have zero intersection and span the unique candidate two-plane. Check its intersections with the other planes and disregard purely common-normal lines. The capacity in dimension 1,2,3 is therefore at most 1,3,4. With at most eight reads, the only way to achieve the required twelve phase-separation incidences is four phases of dimension two. Phase 2 is excluded. The possible cover lists on phases (0,1,3,4) are (124,123,134,234) and (124,234,134,123). The first leaves the compatible triple 013 at t=1; the second leaves the compatible triple 014 at t=2. Any remaining common-only phase cannot spoil the compatible triple. This rules out eight in the stated raw-transcript model.

For nine reads on exactly three phases, each phase must cover all four separations, so each dimension is three. In the [five-line incidence chart](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md), each triple of phases has at most one compatible separation and exactly two triples have none, 012 and 134. For these triples, the incidence criterion is necessary only; it does not force the stored directions to give affine inconsistency. Enumerate the three-spaces by picking one transverse projective line from each of the four normal planes and taking the row span. Their rank cannot be ≤2 by the preceding census. The number of distinct three-spaces before imposing joint consistency is (18,27,16,23,24) for phases 0…4. Keep only triples of such spaces with a coefficient/augmented rank gap at all four separations. This leaves 16 and 23 assignments. Checking a single initial label d suffices for the count because switching the start is a common invertible affine change in the five-phase pullback, not a change in which numerical rows were measured at absolute phase a. The displayed example is independently checked at every d.

## Archive routes and scope

The [partial-spread archive](https://github.com/eliottcassidy2000/math/commit/f83eaf137cd4c4ddcefec54772469dd9850d662d) suggests enumerating native subspaces, not pairs of labeled readings. The [eighth-wedge two-shear chart](https://github.com/eliottcassidy2000/math/commit/6a171d4d8f50a4ee9f331c19e69eb652eaee34c3) suggests that two stored rows can be recombined differently after a branch is known. The [prime-guard two-slot checksum](https://github.com/eliottcassidy2000/each-problem/commit/39b1698065c220ccdb68221bc8de439fedb160c6) is a distinct example of separating observable sufficiency from full state reconstruction. These are design analogies, not identifications.

## Replay

Append to the [pinned degree-60 mod-25 fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs). The following enumerates the row-space assignments; the proof above supplies the eight-read lower bound.

```js
{
let S=V(1,1),x=V(1);for(let i=0;i<5;i++)x=mul(x,S);S=add(S,add(x,scale(add(S,V(1),25),-1,25),25),25);
function inv(e){let i=V(1),v=e;for(let n=3123;n;n>>=1,v=mul(v,v,5))if(n&1)i=mul(i,v,5);i=mul(i,add(V(2),scale(mul(e,i),-1)));if(!eq(mul(e,i),V(1)))throw Error("inverse");return i;}
const U=[...new Map(entries.map(a=>[a.e.join(),{d:a.b%5,v:a.e,i:inv(a.e)}])).values()];
const B=new Map();for(const a of U)for(const b of U)if(a.d!==b.d){let z=mul(a.v,b.i); B.set(z.join(),[a.d,b.d]);}
const ds=[0,1,2,3,4],D=Array.from({length:3125},(_,n)=>ds.map(i=>Math.floor(n/5**i)%5)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),5);
function rank(A){A=A.map(x=>x.slice());let r=0;for(let c=0;c<A[0].length&&r<A.length;c++){let j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let b=ds.find(x=>mod(x*A[r][c],5)===1);A[r]=A[r].map(x=>mod(x*b,5)); for(let k=r+1;k<A.length;k++){let v=A[k][c];A[k]=A[k].map((x,i)=>mod(x-v*A[r][i],5));}r++;}return r;}
const banks=Array.from({length:5},()=>Array.from({length:5},()=>[]));
for(const [k,[d,e]] of B)banks[d][e].push(k.split(",").map(Number));
const norm=v=>{const a=v.find(Boolean);return scale(v,[0,1,3,2,4][a],5);};
const raw=Array.from({length:5},()=>[null]), trans=Array.from({length:5},()=>[null]), normal=[];
for(let t=1;t<5;t++){
 let b=ds.map(i=>V(...ds.map(j=>+(i===j))));const map=[];
 for(let a=0;a<5;a++){
  const L=banks[a][mod(a+t,5)],c=L[0],W=L.map(v=>v.map((x,i)=>mod((x-c[i])/5,5)));
  const vs=D.filter(y=>y.find(Boolean)===1&&W.every(v=>dot(v,y)===0));
  raw[a][t]=vs; map[a]=vs.map(n=>norm(b.map(v=>dot(n,v))));b=b.map(v=>ev(v,S,5));
 }
 const [shared]=map[0].filter(x=>map.every(v=>v.some(y=>eq(x,y))));if(!shared)throw Error("missing shared normal");normal[t]=shared;
 for(let a=0;a<5;a++)trans[a][t]=raw[a][t].filter((_,i)=>!eq(map[a][i],shared));
}
function key(A){A=A.map(v=>v.slice());let r=0;for(let c=0;c<5;c++){
 const j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;
 [A[r],A[j]]=[A[j],A[r]];A[r]=scale(A[r],[0,1,3,2,4][A[r][c]],5);
 for(let i=0;i<A.length;i++)if(i!==r)A[i]=add(A[i],scale(A[r],-A[i][c],5),5);
 r++;
}return [r,A.slice(0,r).map(v=>v.join('')).join('/')];}

const nativeForms=Array.from({length:5},()=>[null]);
for(let t=1;t<5;t++){
 let b=ds.map(i=>V(...ds.map(j=>+(i===j)))), z=banks[0][t][0].map(x=>x%5);
 for(let a=0;a<5;a++){
 const v=banks[a][(a+t)%5][0],off=V(...v.map((x,i)=>mod((x-z[i])/5,5)));
 nativeForms[a][t]=raw[a][t].map(n=>({n,s:b.map(w=>dot(w,n)),o:dot(n,off)}));
 z=ev(z,S,25);b=b.map(v=>ev(v,S,5));
 }
}
function menu(a){
 const W=new Map(),L=trans[a];
 for(const A of L[1])for(const B of L[2])for(const C of L[3])for(const D of L[4]){
  const [rk,id]=key([A,B,C,D]);if(rk===3&&!W.has(id))W.set(id,[A,B,C,D]);
 }
 return [...W.keys()].map(id=>{
   const basis=id.split('/').map(x=>Array.from(x,Number));
   const t=nativeForms[a].map(F=>F?.filter(f=>key([...basis,f.n])[0]===3));
   return {id,basis,t};
 });
}
const Men=ds.map(menu);
const hits=(x,y,z)=>{
 const U=[...x,...y,...z];const P=U.map(w=>w.s);return rank(P)<rank(U.map(w=>[...w.s,w.o]));
};

const counts={};
for(let i=0;i<3;i++)for(let j=i+1;j<4;j++)for(let k=j+1;k<5;k++){
 let n=0; const types=new Set();
 for(const A of Men[i])for(const B of Men[j])for(const C of Men[k])
  if([1,2,3,4].every(t=>hits(A.t[t],B.t[t],C.t[t]))){n++;types.add([A,B,C].map(W=>W.t.slice(1).map(F=>F.length).join('')).join('/'));}
 counts[''+i+j+k]=n;
 for(const type of types)if(!['1111/1111/1111','1111/1111/1161'].includes(type))throw Error('unexpected intersection types');
}
if(counts['012']!==16||counts['134']!==23||Object.values(counts).reduce((s,v)=>s+v,0)!==39)throw Error('three-phase count');
console.log(counts);
}
```


## One erased raw read

If storage is confined to just three phase ports, the exact price is **twelve reads** for one marked erasure. After any erasure at one port that port still needs a transverse line for every separation; otherwise only two ports can contribute transverse equations in that separation. No two-dimensional space can do this, hence at least four reads at every port. Conversely append the sum of the three stored basis rows at each port in the displayed 012 bank; any three of each group of four recover its row space. This works across all 20 actual charts.

Moreover **no single appended read protects an existing nine-read three-port bank**, even if appended at a new port. If appended at an existing port, an untouched port still has only two reads after an erasure there and loses some branch. If appended at a new port, that one direction can be transverse in at most one separation. At any old port its three-dimensional row space contains at most one of the four two-dimensional membership planes (pairs have a four-dimensional sum), so for at least three separations the usable transverse intersection is just one line. Each such line is lost under some erasure of a basis row. Pick a separation other than the one covered by the new port, and erase a necessary row in an old port. Only two ports can then contribute transverse constraints. This does not price all possible four- or five-port banks designed from scratch.


In fact the minimum augmentation of any of the **39** stored three-phase banks is **three reads**, even with new ports allowed. The same 39-bank enumeration shows at least two of its old ports have a one-dimensional transverse intersection for *every* separation (the projective intersection-size patterns are `1111/1111/1111` or `1111/1111/1161`, ordering by increasing phase). If both new reads are placed at new ports, they can cover at most three separations in total (disjoint one-dimensional coverage at separate ports, or the two-plane table if at the same port). Choose an uncovered separation; at a port with all four unique lines one basis-row erasure kills its only transverse line in that separation. If exactly one new port is used, an old port with at least three vulnerable branches remains unreinforced, while the new port can cover only one. If neither is used, some old port is still unreinforced and losing a transverse line there leaves only two ports. Conversely one parity row per old port is the three-read construction above. This augmentation claim is distinct from designing a minimum fault-tolerant bank from scratch.
