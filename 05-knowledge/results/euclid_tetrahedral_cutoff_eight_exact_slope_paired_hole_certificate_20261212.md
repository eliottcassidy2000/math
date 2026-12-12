# Exact tetrahedral cutoff-eight slope 30, via paired hole charges

The maximum center density of translates of the 20-point simplex
\[
 T=\{x\in\mathbb Z_{\ge0}^3:\sum x_i\le3\}
\]
in the integer lattice is exactly **1/30**, without any lattice or periodicity restriction. Hence the three-short-mark cutoff-eight monomial population slope is 30 in long-cutoff units, even when tags vary with population. This is an independent weighted-hole proof of [Cauchy's simultaneous halo certificate](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38), complementary to [Gauss's index-30 lattice](https://github.com/eliottcassidy2000/math/blob/4ff17c77e972b2c034e66998193f0266dd842edb/05-knowledge/results/gauss_square_zero_population_signed_simplex_shadows_20261212.md) and [Fermat's tag/packing equivalence](https://github.com/eliottcassidy2000/math/blob/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3/05-knowledge/results/fermat_square_zero_jet_slopes_discrete_and_continuous_simplex_packings_20261212.md).

## Two shadow packings on the same centers

Write ||x|| for the larger of the total positive and total negative coordinate magnitudes. The center condition is that distinct centers have distance at least four. Replace each simplex by the 28-point shadow S defined by positive sum ≤2, negative sum ≤1. Both S and its reflected set −S pack on the same centers because their internal differences have norm at most three.

For any uncovered site z in one shadow packing, put m(z)=the number of centers at distance at most two from z. A hole with m(z)>0 sends charge 1/m(z) to each such center, for a total of exactly one. At a center c let w_+(c) and w_−(c) be the charges from the S and −S packings separately.

**Local lemma:** for every center, w_+(c)+w_−(c)≥4. The finite proof below uses only the radius-four ball of centers about c, to see coverage and multiplicities in the radius-two ball. This is smaller than a proof by an expanded halo and does not need the two charges to be individually ≥2.

Double-count the charges on a large integer box. The total from centers is at least four per center, while the two shadow packings together have two holes per ambient site minus 56 covered sites per center, up to a boundary correction O(side²). Thus every upper center density δ obeys 4δ≤2−56δ, giving δ≤1/30. The homomorphism x↦x_1+5x_2+19x_3 modulo 30 is injective on T (20 residues verified), so its kernel attains 1/30. Fermat's reduction gives the uniform physical lower B/D≥30r; Gauss's lift has B/D≤30r+O(1).

## Finite local lemma

Translate the tested center to zero.

1. A hole has at most three centers at distance ≤2. For the plus shadow the candidate centers lie in the radius-two ball and outside −S, and must be pairwise distance ≥4. The verifier colors this finite adjacency graph for an exact clique bound of three; reflect for the other shadow. Hence 6w is integer and every hole in a center's ball contributes at least two units.
2. Enumerate the coverage of the 27 sites in the radius-two ball not in the central S. A branch either declares a site a hole and forbids its covering centers, or chooses the unique compatible center covering it. Only centers at distance 4 from zero are possible. Keep at most six holes: seven already contribute at least 14 units, enough that the second shadow cannot form a counterexample. The recursion finds 163 coverage leaves.
3. At each coverage leaf compute a lower score on 6w by maximizing each hole's possible multiplicity separately. Besides centers required by the coverage, optional radius-four centers must not conflict with those centers or cover a declared hole. For each hole it suffices to check existence of one extra center, or of two mutually compatible extra centers, since multiplicity is at most three. This lower-bounds every extension. The minimum lower score is 11, and only 21 leaves have lower score at most 12 (three at 11, eighteen at 12).
4. Any counterexample to the paired lemma has both lower scores≤12 and their sum<24, since neither is below 11. Reflect one of the 21 low leaves and pair them. Merge their required centers, reject conflicts and hole violations, then bound every declared hole's multiplicity simultaneously against both sets of constraints. Six ordered pairs survive the incompatibility test, and the combined lower score is at least 28 on all six, greater than 24. This excludes every counterexample.

No optimizations in the individual multiplicity bounds assume optional centers can actually coexist: independently maximizing them can only make the inferred charge smaller. The included replay checks the bounds and does not rely on an external solver.

Independent simultaneous result: [Cauchy's unweighted halo proof](https://github.com/eliottcassidy2000/math/commit/ce2c851d74dda5fdb8037a55211fd08c49cbdf38).

```js
function maxNbr(R){
 const V=[],norm=a=>Math.max(a.reduce((s,x)=>s+Math.max(0,x),0),a.reduce((s,x)=>s+Math.max(0,-x),0));
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){const a=[-x,-y,-z];if(norm(a)>R)continue;if(a.reduce((s,z)=>s+Math.max(0,z),0)>2||a.reduce((s,z)=>s+Math.max(0,-z),0)>1)V.push([x,y,z]);};
 const N=V.map((x,i)=>V.reduce((m,y,j)=>norm(x.map((z,k)=>z-y[k]))>3?m|(1n<<BigInt(j)):m,0n));
 const bits=V.map((_,i)=>1n<<BigInt(i)),I=new Map(bits.map((b,i)=>[b,i]));
 let best=0,ex=[],nodes=0;
 function go(P,A){nodes++;
  const O=[],C=[];let c=0,Q=P;
  while(Q){c++;let R=Q;while(R){const b=R&-R,i=I.get(b);Q^=b;R^=b;R&=~N[i];O.push(i);C.push(c);}}
  for(let k=O.length-1;k>=0;k--){if(A.length+C[k]<=best)return;const i=O[k],next=P&N[i],B=A.concat(i);if(next)go(next,B);else if(B.length>best){best=B.length;ex=B.map(i=>V[i]);}P^=bits[i];}
 }
 go((1n<<BigInt(V.length))-1n,[]);return {R,best,nodes,ex};
}
function patterns(R,budget=6,cap=5e6){
 const norm=a=>Math.max(a.reduce((s,x)=>s+Math.max(0,x),0),a.reduce((s,x)=>s+Math.max(0,-x),0));
 const D=[],S=[];for(let a=-3;a<=3;a++)for(let b=-3;b<=3;b++)for(let c=-3;c<=3;c++){const p=[a,b,c];if(norm(p)<=3)D.push(p);if(p.reduce((s,x)=>s+Math.max(0,x),0)<=2&&p.reduce((s,x)=>s+Math.max(0,-x),0)<=1)S.push(p);}
 const set=new Set(S.map(String)),points=[],cl=[],centers=[],P=new Map(),where=[];
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)for(let z=-R;z<=R;z++){
  const a=[x,y,z];if(norm(a)>R)continue;if(set.has(String(a)))continue;points.push(a);const L=[];
  for(const s of S){const c=a.map((v,i)=>v-s[i]);if(norm(c)<=3)continue;const k=String(c);
    if(!P.has(k)){P.set(k,centers.length);centers.push(c);where.push([]);}
    const i=P.get(k);L.push(i);where[i].push(points.length-1);
  }
  cl.push(L);
 }
 const N=centers.map(c=>D.flatMap(v=>{const d=P.get(String(c.map((x,i)=>x+v[i])));return d===undefined?[]:[d];}));
 let nodes=0,answer=[],dead=0,leaves=0,list=[],min=Infinity,mind=[];const skip=[];const near=[];for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)for(let z=-4;z<=4;z++){const v=[x,y,z];if(norm(v)<=4&&norm(v)>3)near.push(v);}const dis=(a,b)=>norm(a.map((v,i)=>v-b[i]));const ct=new Int32Array(cl.map(x=>x.length)),ban=new Int16Array(centers.length),hit=new Uint8Array(cl.length);
 function go(seq,left){
  if(++nodes>cap)return null;
  let best=29,L=-1;
  for(let i=0;i<ct.length;i++)if(!hit[i]){if(ct[i]<best){best=ct[i];L=i;if(!best)break;}}
  if(L<0){leaves++;const H=skip.map(i=>points[i]), B=seq.map(i=>centers[i]);const avail=near.filter(c=>!B.some(x=>dis(c,x)<=3)&&!H.some(x=>set.has(String(x.map((v,i)=>v-c[i])))));
 let ds=H.map(x=>{const already=1+B.filter(y=>dis(x,y)<=2).length;const V=avail.filter(c=>dis(c,x)<=2);if(already===3||!V.length)return already;if(already===2)return 3;return V.some((c,i)=>V.slice(i+1).some(d=>dis(c,d)>3))?3:2;});const score=ds.reduce((v,d)=>v+6/d,0);
 if(score<min){min=score;mind={H,B,ds,avail};}if(score<=12)list.push({H,B,score});
 return false;}
  const cur=cl[L].filter(i=>!ban[i]).sort((i,j)=>where[j].length-where[i].length);
  for(const x of cur){
   for(const h of where[x])hit[h]++;
   for(const b of N[x])if(!ban[b]++)for(const h of where[b])ct[h]--;
   const r=go(seq.concat(x),left);if(r!==false)return r;
   for(const b of N[x])if(!--ban[b])for(const h of where[b])ct[h]++;
   for(const h of where[x])hit[h]--;
  }
  if(left){hit[L]=1;skip.push(L);for(const b of cl[L])if(!ban[b]++)for(const h of where[b])ct[h]--;const r=go(seq,left-1);if(r!==false)return r;for(const b of cl[L])if(!--ban[b])for(const h of where[b])ct[h]++;hit[L]=0;skip.pop();}
  return false;
 }
 const res=go([],budget);return {R,res,nodes,dead,points:points.length,centers:centers.length,leaves,min,list};
}
function combine(P){
 const neg=x=>x.map(v=>-v), n=a=>Math.max(a.reduce((s,x)=>s+Math.max(0,x),0),a.reduce((s,x)=>s+Math.max(0,-x),0)),dis=(a,b)=>n(a.map((x,i)=>x-b[i]));
 const D=[];for(let x=-4;x<=4;x++)for(let y=-4;y<=4;y++)for(let z=-4;z<=4;z++)if(n([x,y,z])===4)D.push([x,y,z]);
 const inS=p=>p.reduce((s,x)=>s+Math.max(0,x),0)<=2&&p.reduce((s,x)=>s+Math.max(0,-x),0)<=1;
 let ct=0,min=Infinity;
 for(const p of P)for(const q0 of P)if(p.score+q0.score<24){
  const q={H:q0.H.map(neg),B:q0.B.map(neg)};const J=[...new Map(p.B.concat(q.B).map(x=>[x.join(),x])).values()];
  if(J.some((a,i)=>J.slice(i+1).some(b=>dis(a,b)<=3)))continue;
  if(J.some(c=>p.H.some(x=>inS(x.map((v,i)=>v-c[i])))||q.H.some(x=>inS(x.map((v,i)=>c[i]-v)))))continue;
  ct++;
  const V=D.filter(c=>!J.some(y=>dis(c,y)<=3)&&!p.H.some(x=>inS(x.map((v,i)=>v-c[i])))&&!q.H.some(x=>inS(x.map((v,i)=>c[i]-v))));
  const H=p.H.concat(q.H);
  const ds=H.map(x=>{const already=1+J.filter(y=>dis(x,y)<=2).length;const E=V.filter(c=>dis(c,x)<=2);if(already===3||!E.length)return already;if(already===2)return 3;return E.some((c,i)=>E.slice(i+1).some(d=>dis(c,d)>3))?3:2;});
  min=Math.min(min,ds.reduce((v,d)=>v+6/d,0));
 }
 return {ct,min};
}
const mul=maxNbr(2), P=patterns(2), j=combine(P.list);
if(mul.best!==3||P.res!==false||P.min!==11||P.leaves!==163||P.list.length!==21||j.ct!==6||j.min!==28)throw Error("certificate");
const T=new Set();for(let a=0;a<=3;a++)for(let b=0;a+b<=3;b++)for(let c=0;a+b+c<=3;c++)T.add((a+5*b+19*c)%30);
if(T.size!==20)throw Error("upper");
console.log({multiplicity:mul.best,patterns:P.leaves,lowPatterns:P.list.length,pairs:j.ct,minPairedScore:j.min});
```
