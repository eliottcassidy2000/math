# Quotients of moving actual fourth-face defects at precision 25

In the [actual shared-donor chart and pinned replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/501f2e27fc900f18feb3be54ecd210b6177cc7c7/notes/project11-actual-fourth-residual-second-digit.md), form the full unit quotient E(a,b)/E(a',b') in R=(Z/25)[Y]/(Y^5−Y−1). Do not replace E by a lifted shifted quadratic. The balanced coefficient decoder for one moving defect is [here](https://github.com/eliottcassidy2000/math/blob/0fb2561c114a6f846047a47d7584e33cf04cdbf5/research/project11_actual_fourth_defect_all_depth_two_scalar_decoder.md).

**The 15,625 ordered pairs give 2,605 quotients.** For b,b' distinct modulo 5, there are 2,500 quotients, each from exactly five pairs: the only ambiguity is simultaneous multiplication of both defects by 1+5h(Y+3), h in F5. For equal residues there are 100 quotients from 25 pairs each and five from 125 pairs each. Those last five are exactly 1+5h(Y+3), including 1.

## Proof by reduction and tangent planes

Let b=d+5k with d,k in {0,…,4}. The 25 defects at a fixed d form E_d times 1+5W_d. Here E_d=E(0,d), and W_d is the F5 span of u_d=(E(1,d)−E_d)/(5E_d) and v_d=(E(0,d+5)−E_d)/(5E_d). Division by 5 is performed before reduction, then division by the residue of E_d. The [pinned replay](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs) verifies the whole affine formula, through all 625 donor presentations. The coordinates below are in the order 1,Y,…,Y^4:

| d | u_d | v_d |
|---|---|---|
|0|3,1,0,0,0|4,2,4,3,2|
|1|3,3,0,1,2|0,2,0,1,2|
|2|3,3,0,1,3|0,3,0,4,2|
|3|4,3,1,3,3|4,3,4,2,2|
|4|3,1,2,0,2|0,0,2,0,2|

Every plane contains ℓ=(3,1,0,0,0): respectively it is u, u−v, u+v, u+v, u−v. Distinct planes meet exactly in that line, as the five classes of v in the quotient by ℓ are nonzero and pairwise nonproportional. The kernel of difference from W_d × W_e has size 5 for d≠e and 25 for d=e. This difference computes the multiplicative quotient exactly in the second digit because (5R)^2=0.

To separate the residue types, let Q_d=(Y+d+1)^2−1 over F5. A cross-product equality between two quotient words is an equality of polynomials, since its degree is at most four, below the field generator's degree five. The two roots of Q_d are −d and −d−2. Regard these as the edges of a 5-cycle on F5. For unequal edges, a reduced quotient with two roots left on each side identifies both original edges. A reduced quotient with one root on each side identifies an ordered path of length two in that cycle, and there is only one such path for the given endpoints. Neither case equals the identity. Thus all 20 ordered unequal-residue types are disjoint, each with 5^3 values and five pairs per value. At equal residues the union is the union of five planes through one common line, of size 5+5(25−5). A line point occurs in every plane and an off-line point in just one. This proves the multiplicities.

## Reduced test

After the published replay defines `entries`, `mul`, `V`, and `mod`, append the following to reproduce the planes. Verify each intersection by enumerating its 25 coordinates, or simply project along (3,1,0,0,0).
```js
function pow(a,n) {
  let z=V(1);
  for (;n;n>>=1,a=mul(a,a,5)) if(n&1)z=mul(z,a,5);
  return z;
}
for(let d=0;d<5;d++){
  let E=(a,b)=>entries.find(x=>x.a===a&&x.b===b).e;
  let D=E(0,d), inv=pow(D,3123); // 5^5−2
  let tangent=X=>mul(X.map((x,i)=>mod((x-D[i])/5,5)),inv,5);
  console.log(d,tangent(E(1,d)),tangent(E(0,d+5)));
}
```

The common multiplier fixes ratios but is observable on the individual fourth defects. Whether that simultaneous ambiguity lifts beyond precision 25 is a different question. Neither the quotient nor its ambiguity identifies a formal pivot in a Lean source.

## The next digit: the shared ambiguity splits on 90% of mixed quotient words

The independent [three-read census](https://github.com/eliottcassidy2000/math/blob/b3344cbf6f24856dc29d93eb9886c1033f8f30d2/research/project11_actual_fourth_defect_movable_quotient_three_reads.md) counts the mod-25 words. To distinguish the common multiplier from a genuine all-digit invariance, lift the comparison to mod 125.

Each mixed mod-25 word represents five coarse donor pairs. Each such coarse pair contributes an affine 3-plane of 125 next-digit quotient words. For 2,250 of the 2,500 mixed mod-25 words these five planes are disjoint; for the other 250 they are identical. **No intermediate splitting occurs.** The persistent words are exactly 25 each at the ten ordered residue pairs corresponding to the unordered pairs {0,1}, {0,2}, {0,4}, {2,3}, {2,4}. Thus there are 1,437,500 mixed words mod 125. Their ordered pair multiplicities at this precision are respectively 5 (split) and 25 (persistent).

To justify the finite reduction, put a=a0+5h and b=b0+25k with fixed a0<5,b0<25. The analytic dependence in the marked decoder shows each coefficient of E is independent of a modulo 5 as a polynomial after substituting the correcting digit series. Terms quadratic in 5h are therefore divisible by 125, as are terms quadratic in 25k and mixed terms. The two high increments are affine and their direction vectors are the lower tangents u_d,v_d, because Taylor differentiation of the first a-dependent and b-linear terms uses the same reduced expressions. The replay below separately checks those two increments at every coarse donor. Dividing two defects multiplies W_d+W_e by the residue of the quotient. At each fixed mixed coarse word the subspace is therefore the same across all five representatives: only translations can differ, and two cosets either agree or are disjoint. The reported multiplicities follow since mapping the 25×25 pairs of free next digits onto each 125-word coset has fibers of size five.

Append the following to the same pinned upstream replay. It compares the affine cosets directly instead of enumerating all 9,765,625 ordered pairs of mod-125 defects.
```js
const J4=fixture(4), J5=fixture(5), coarse=[];
const mm=(x,y)=>mul(x,y,5);
function ep(a,b) {
  const ts=[];
  for(let t=mod(2*b*b,5);t<25;t+=5) if(J4.solve(a,b,t)) ts.push(t);
  if(ts.length!==1) throw Error("correction at 25");
  const hits=[];
  for(let t=ts[0];t<125;t+=25) {
    const q=J5.solve(a,b,t);
    if(q) hits.push(q.E.map(x=>mod(x,125)));
  }
  if(hits.length!==1) throw Error("correction at 125");
  return hits[0];
}
function inverse125(e) {
  let z=e, i=V(1);
  for(let n=3123;n;n>>=1,z=mm(z,z)) if(n&1)i=mm(i,z);
  for(const m of [25,125]) i=mul(i,add(V(2),scale(mul(e,i,m),-1,m),m),m);
  if(!eq(mul(e,i,125),V(1))) throw Error("inverse");
  return i;
}
for(let a=0;a<5;a++)for(let b=0;b<25;b++){
  const e=ep(a,b); coarse.push({a,b,d:b%5,e,iv:inverse125(e)});
}
const ds=[...Array(5).keys()];
const get=(a,b)=>coarse.find(x=>x.a===a&&x.b===b);
const tang=(X,D,h)=>mm(X.map((x,j)=>{
  if((x-D.e[j])%h) throw Error("lower digits changed");
  return mod((x-D.e[j])/h,5);
}),D.iv);
const W=ds.map(d=>{
  const o=get(0,d),u=tang(get(1,d).e,o,5),v=tang(get(0,d+5).e,o,5);
  for(const q of coarse.filter(x=>x.d===d)){
    if(!eq(tang(ep(q.a+5,q.b),q,25),u)||
       !eq(tang(ep(q.a,q.b+25),q,25),v)) throw Error("tangent");
  }
  return ds.flatMap(i=>ds.map(j=>add(scale(u,i,5),scale(v,j,5),5)));
});
const uniq=L=>[...new Map(L.map(v=>[v.join(),v])).values()];
const P=W.map(X=>W.map(Y=>uniq(X.flatMap(x=>Y.map(y=>add(x,y,5))))));
const B=new Map();
for(const x of coarse)for(const y of coarse)if(x.d!==y.d){
  const z=mul(x.e,y.iv,125), k=z.map(v=>v%25).join();
  if(!B.has(k)) B.set(k,[]);
  B.get(k).push([x.d,y.d,z]);
}
const hist={}, persistent={};
for(const L of B.values()){
  if(L.length!==5) throw Error("coarse fiber");
  const C=new Set();
  for(const [d,f,z] of L){
    if(d!==L[0][0]||f!==L[0][1]||P[d][f].length!==125) throw Error("fiber type");
    const top=z.map(v=>Math.floor(v/25));
    C.add(P[d][f].map(w=>add(top,mm(z,w),5).join()).sort().join(";"));
  }
  hist[C.size]=(hist[C.size]||0)+1;
  if(C.size===1){
    const k=L[0].slice(0,2).join(); persistent[k]=(persistent[k]||0)+1;
  }
}
if(hist[1]!==250||hist[5]!==2250||Object.keys(hist).length!==2||
   Object.keys(persistent).length!==10||Object.values(persistent).some(n=>n!==25))
  throw Error("quotient census");
console.log({hist,persistent});
```
