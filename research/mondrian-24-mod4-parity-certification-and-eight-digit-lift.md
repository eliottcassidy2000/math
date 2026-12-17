# The second Mondrian bit improves fault tolerance without eliminating a parity placement

Fix Slaughter's labeled 24-piece contact graph, normalize height by 2, and retain the supports with four odd widths and six odd normalized heights as in the [two-axis parity sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/53d0383b7f57aa1821f61af196c9949e9852c7c6/research/mondrian-24-two-axis-parity-sieve-and-sharp-reads.md). The target is **certifying the published parity placement** from tile widths and heights reported modulo 4. Other mod-4 patterns in the same correct parity class are not different targets. This is a local residue model, not the integral realization problem.

* All **195** parity placements lift not merely modulo 4, but compatibly through modulus **256** with the true boundary dimensions and the true area read at each stage.
* There are exactly **9,109,504** distinct ordered mod-4 width/height arrays. Of the 195 parity placements, 112 have 32,768 such lifts apiece and 83 have 65,536.
* The fixed budgets for the published placement are **3 clean**, **5 with one flagged erasure**, and **8 with one wrong whole tile report**, rather than the parity-only 3, 5, 9. There are exactly two optimal eight-site banks, {1,2,3,12,13,15,18,23} and {1,3,12,13,15,18,23,24}. With one wrong report plus one erasure the minimum remains 12 (20 banks at mod 4). The nearest alternative still differs in just four tiles, so two wrong reports cannot be corrected in this model regardless of bank size.

## Why every parity placement lifts through eight bits

Normalize the boundary to W=16128 and Y=6600, so W≡0 mod 256, Y is even, and A=4435200≡0 mod 256. A potential difference on one contact graph gives a signed conserved flow on the other. This statement holds over Z here, not just mod 2: check it on unit vertex potentials. Every interior basis vector has zero opposite divergence, and the two terminal basis vectors give opposite unit flows between the other terminals. Thus the two axes can be built by potentials with prescribed endpoint differences.

Given any surviving parity placement, choose a vertical-contact potential for width taking values only in {0,1}; its terminals both have value zero. Its width edge differences are exactly zero outside the odd-width support and are ±1 on that support. In the horizontal graph, form components using just those odd-width edges. No one of the twelve possible odd-width supports connects the horizontal terminals (verified by a component search on these twelve masks). The parity potential for height is constant on each of these components: disjointness of the two odd supports forces that. Choose a height potential constant on each component, with the same prescribed parity, giving the bottom component value zero and top component value 6600. Then odd-width edges have zero height difference, and all other edges have zero width difference. Each product is therefore zero mod 256, just as the true area is. The modular endpoint conditions are met, so reducing the one constructed array gives compatible lifts at every lower precision. It does not satisfy positive integer side and area constraints, nor does it settle modulus 512, where the area ceases to be zero.

## Exact enumeration and certification replay

In mod 4, for a fixed pair of disjoint parity supports, equal-area products are zero precisely when every odd edge on one axis has edge value zero on the other axis. All remaining products are between two even residues and already vanish. Therefore the mod-4 lift count factors into two independent axis enumerations within a fixed parity placement. To enumerate axis potentials, retain their parity lift e from the {0,1} representative. Adjusting each potential by twice a binary vector changes edge differences by 2v, so opposite divergence modulo 4 is a binary linear equation for v. The replay buckets v by its binary divergence and looks up the required half-divergence of e. Each contact graph is connected, so potentials normalized at the zero terminal map injectively to edge values.

For each alternative parity placement form the mod-4 disagreement masks on the two axes separately, then combine them by union. Masks that properly contain others can be dropped. A certifying bank with e erased tile reports and f wrong tile reports must hit each remaining disagreement mask at least e+2f+1 times. This is necessary and sufficient by comparing the published report vector to each alternative, since either hypothesis can assign its own faults. The replay checks these quotas by branching on a deficient mask.

```js
const enumerate=()=>{
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const vertices=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
const bit=j=>1<<(j-1);
const mask=A=>A.reduce((m,j)=>m|bit(j),0);
function pop(m){let n=0;for(;m;m&=m-1)n++;return n}
function even(G,S){
 const P=new Set;
 for(const [i,[u,v]] of G.entries())if(S&(1<<i))
   for(const x of [u,v]) P.has(x)?P.delete(x):P.add(x);
 return !P.size;
}
function supports(P,F,size){
 const a=vertices(P), E=P.map(e=>e.map(x=>a.indexOf(x))), out=[];
 for(let p=0;p<1<<(a.length-2);p++){
  const P0=p<<1; let s=0;
  for(const [i,[u,v]] of E.entries())if(((P0>>u)^(P0>>v))&1)s|=1<<i;
  if(pop(s)===size&&even(F,s))out.push(s);
 }
 return out;
}
const W=supports(V,H,4), Y=supports(H,V,6);
const pairs=W.flatMap(w=>Y.filter(y=>!(w&y)).map(y=>[w,y]));
const w0=mask([11,12,14,18]), y0=mask([1,2,3,20,23,24]);
if(W.length!==12||Y.length!==29||pairs.length!==195||
 !pairs.some(([w,y])=>w===w0&&y===y0)) throw Error("paired census");


function extend(P,F,size){
 const sites=vertices(P),fp=vertices(F),n=sites.length-2,PE=P.map(([a,b])=>[sites.indexOf(a),sites.indexOf(b)]),FE=F.map(([a,b])=>[fp.indexOf(a),fp.indexOf(b)]);
 function edge(x){return PE.map(([u,v])=>((x>>v)&1)-((x>>u)&1))}
 function sig(e){let z=Array(fp.length).fill(0);FE.forEach(([u,v],i)=>{z[u]+=e[i];z[v]-=e[i]});return z;}
 const fibers=new Map();for(let j=0;j<1<<n;j++){const e=edge(j<<1),s=sig(e).reduce((m,f,i)=>m|((f&1)<<i),0);(fibers.get(s)??(fibers.set(s,[]),fibers.get(s))).push(e);}
 let out=[];
 for(let j=0;j<1<<n;j++){
 const e=edge(j<<1),w=e.reduce((m,z,i)=>m|((z&1)<<i),0);if(pop(w)!==size)continue;
 const s=sig(e);if(s.some(z=>z&1))continue;
 const a=fibers.get(s.reduce((m,f,i)=>m|((f>>1&1)<<i),0))??[];
 out.push([w,a.map(v=>{let r=e.map((x,i)=>(x+2*v[i])&3);return [r.reduce((m,x,i)=>m|(!!x<<i),0),r]})]);}
 return out;}
const X=extend(V,H,4),Y4=extend(H,V,6);
const R=new Map();let n=0;const exact=[];const vx=V.map(e=>(e[1]-e[0])&3),hy=H.map(e=>((e[1]-e[0])/2)&3);
for(const [w,L] of X)for(const [y,Q] of Y4)if(!(w&y)){
 const v=L.filter(([s])=>!(s&y)),h=Q.filter(([s])=>!(s&w));
 let c=v.length*h.length;if(c){R.set(w+','+y,c);exact.push([w,y,v,h]);}n+=c;}
return {w0,y0,counts:[X.length,Y4.length,X.filter(a=>a[1].length).length,Y4.filter(a=>a[1].length).length,n,R.size],dims:[X.map(a=>a[1].length),Y4.map(a=>a[1].length)],hist:[...R.values()].reduce((a,b)=>(a[b]=(a[b]??0)+1,a),{}),actual:exact.some((e)=>e[2].some(v=>v[1].join()===vx.join())&&e[3].some(v=>v[1].join()===hy.join())),exact,vx,hy};

};
const r=enumerate(),pop=x=>x.toString(2).replace(/0/g,"").length;
if(r.counts.join()!=="12,29,12,29,9109504,195"||!r.actual||
 r.hist[32768]!==112||r.hist[65536]!==83)throw Error("lift count");
const minimal=A=>{const out=[];for(const x of [...new Set(A)].sort((a,b)=>pop(a)-pop(b)))
 if(!out.some(y=>(x&y)===y))out.push(x);return out;};
const ds=[];
for(const [w,y,B,C] of r.exact)if(w!==r.w0||y!==r.y0){
 const D=(A,t)=>minimal(A.map(([_,x])=>x.reduce((v,a,i)=>v|(+(a!==t[i])<<i),0)));
 const l=D(B,r.vx),h=D(C,r.hy);ds.push(...minimal(l.flatMap(a=>h.map(b=>a|b))));
}
const m=minimal(ds);
if(m.length!==43||Math.min(...m.map(pop))!==4)throw Error("distance");
for(const [q,depth,want] of [[1,3,26],[2,5,2],[3,8,2],[4,12,20]])for(let d=0;d<=depth;d++){
 const seen=new Set(),hit=new Set();
 function go(s,k){if(seen.has(s))return;seen.add(s);let x=m.find(x=>pop(x&s)<q);
 if(x===undefined){hit.add(s);return}if(q-pop(x&s)>k)return;
 for(x&=~s;x;x&=x-1)go(s|(x&-x),k-1);}
 go(0,d);if(hit.size!==(d===depth?want:0))throw Error("budget");
}
```

The [contact rigidity theorem](https://github.com/eliottcassidy2000/math/blob/711a8d774814c98ecbbabc47628ee2201857a6ba/research/mondrian-24-affine-forbidden-ratios-and-contact-rigidity.md) is an integral statement; this lift only witnesses why a residue sieve is weaker. The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) motivates keeping the terminal potential, the [59-adic Pell addresses](https://github.com/eliottcassidy2000/math/blob/3977c8f92222ad6ce3e3e1100070982e77edeb83/research/mondrian-pell-minimum-gap-all-four-59-adic-addresses.md) separate lifting a residue from identifying the named shape, and the [digit-filtered Krawtchouk reads](https://github.com/eliottcassidy2000/math/blob/347911a12cfafd46be8f4856253defedef6addcb/research/gilbreath-krawtchouk-quartic-sextic-septic-triangular-shell-classification.md) illustrate why retaining more digit information may help distinguish hypotheses without removing any of them from the model.

## Conditioning on a separately authenticated phase

[The parallel second-bit-only census](https://github.com/eliottcassidy2000/abstract-structures/blob/c9cc16e6807864163a82c0e2e62f1dbca4569de6/research/mondrian-24-second-bit-lifts-and-exact-clean-banks.md) agrees on the lift count and uses a weaker report: only the second bit of each dimension. It has two mod-4 alternative parity lifts at second-bit distance one from the published record, both differing in the second-bit report at tile 1. Both retain the published odd-width support. Their odd-half-height supports are encoded by masks 2211846 and 9191430, in the tile bit order of the replay.

If the **full second-bit bank** is still read, a separate trusted first-bit pair at **any one of tiles 1, 15, or 23** excludes both distance-one rivals, restoring one-erasure certification of the parity phase. No other singleton does. For one wrong second-bit report a trusted first-bit bank of size **three** is sharp, for example {1,2,11}; there are 90 such optimal banks. A phase reveal is assumed truly authenticated, not subject to the second-bit-report fault. To verify, repeat the factorized enumeration but compare the two axis residues after shifting each right by one. Across wrong parity classes there are 2 lifts at distance 1 and 8 at distance 2 (6 distinct parity pairs at distance 2). For erasure and error respectively, take the parity-disagreement masks of the lifts at distances at most 1 and at most 2 and find minimum hitting sets, using the same recursion with quota one. An unspecified continuous Pell rounding phase is not a substitution for this discrete phase observation.

There is also a geometric condition that removes both distance-one rivals without a first-bit observation: [the exact mod-512 screen](https://github.com/eliottcassidy2000/math/blob/a476baca43f1818e106ae50a7506946ad6cd4d89/research/mondrian-24-first-dyadic-parity-obstruction-mod512.md) keeps only two parity classes and both have the published odd-height support. Merely conditioning the broader mod-4 model on those two parity classes leaves the nearest eligible rival at second-bit distance 3. It follows that the full second-bit bank is again sufficient for one wrong report, and the fixed bank {7,8,9,11,12,13,14,17,18,21,22} also suffices by exhaustive quota three in that broader model. We do not assert that every remaining mod-4 rival extends modulo 512 or that eleven is sharp among such genuinely extendible rivals. The eight-bit survival proof above and the first ninth-bit obstruction are therefore consistent with earlier *read-based* savings.

## The two optimal one-error banks are not related by a contact symmetry

[The parallel joint-bit census](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md) agrees on the parity budgets and also prices a different target, the exact mod-4 lift. For the parity target, one optimal 8-tile bank contains exactly three corners {1,3,23}, and the other contains all four {1,3,23,24}. A corner tile meets a terminal edge in each axis, so the number of corner tiles is invariant under any automorphism preserving the contact graphs and the designated terminals, even allowing reversal or interchange of the axes. Hence no such automorphism or involution exchanges the two banks. The extra tile 24 is not interchangeable with tile 2: the latter meets just one outer axis. Here equal read cost is not a symmetry orbit.
