# The eight exhibited planes exhaust the Q5-planes of the fixed sextic

This is a finite exact geometric restriction on the [open eight-plane target](https://hodge.computer/#case/eight-plane-configuration), not a certificate for its (3,1) class. The [pinned instance](https://github.com/hodge-computer/sextics/blob/6076d97632ca3ddfb84c246c7964c66731ebf36b/data/eight-plane-configuration/instance.rec) has coefficients integral at 5 and reduces to the Fermat sextic. Enumerating all 312 F5-planes on that reduction and testing the first lift mod 25 leaves precisely the eight displayed planes. Each has at most one Q5-lift. The eight known planes do lift, so the census is exact over Q5. In particular the fourfold contains **no plane over Q** and exactly the exhibited eight over Q(i). The number of planes over the algebraic closure is not determined by this computation.

## Reduction and rigidity

Let P0 be a 3-dimensional subspace of the 6-dimensional coordinate vector space, represented by independent rows v_i. Over F5, restriction of the Fermat reduces to
```
sum_(i,j) u_i^5 u_j (v_i dot v_j).
```
The nine monomials are distinct; the plane is contained exactly when it is totally isotropic for the ordinary dot product. These planes are maximal, so P0 is its own orthogonal complement. On a standard Grassmann chart, a first-order correction has three normal vectors w_j modulo P0. Its image in the coefficient space is
```
sum_(i,j) u_i^5 u_j (v_i dot w_j).
```
The pairings identify the normal quotient with the dual of P0. Hence the derivative is injective and its image is exactly the nine-dimensional space spanned by those monomials.

Let M be the integer RREF lift of the residue matrix. The first obstruction is the restriction F(uM)/5 mod 5, taken in the quotient by those nine monomials. Compute this by reducing the exact F(uM) mod 25. A plane lifts mod 25 iff the other **19** coefficients of degree six in three variables all vanish. A nonzero one is therefore a negative certificate for that residue plane, independent of how the residue matrix was lifted. Conversely the vanishing is not in general an indefinite lift, but in our surviving cases the eight source planes provide actual lifts.

Every Q5-plane extends to an integral projective plane on the proper Grassmannian, so it is counted after reduction. If two lifts have the same residue, use their common pivot chart and subtract the two matrices at the first power of 5 where they differ. Taylor expansion would give a nonzero tangent correction in the kernel of the derivative just computed. This is impossible. The known planes Y_i=±sqrt(−1) X_i reduce to the eight survivors with Y_i=±2 X_i, because 5 splits in Q(i). The sign choices are exchanged with their opposites by complex conjugation, so none is rational over Q.

The rigidity argument also works for any geometric residue plane: use v_i^(5) in the pairing, since containment makes their span the orthogonal complement of P0. Therefore every geometric plane in characteristic zero is isolated and reduced by specialization of the normal rank. This does **not** show that the eight exhaust the geometric planes; the obstruction census tests only reductions rational over F5.

## Exact census and replay

The following script takes the pinned instance text as its input. It visits every RREF chart, totaling 2,558,556 matrices before the isotropy check. Of the 312 isotropic planes, 304 have a nonzero 19-coordinate obstruction. The only eight survivors are diagonal graphs with signs 2 or 3 on the diagonal, independently in each of the three pairs.

```js
function audit(instance) {
  const factors=instance.split("F: ")[1].split("\nA:")[0].split(/\s+\+\s+/);
  const inv=d=>{for(let t=1;t<25;t++) if(d*t%25===1) return t; throw Error("nonunit denominator");};
  const terms=factors.map(t=>{
    const m=t.trim().match(/^(\d+)\*(.*?)(?:\/(\d+))?$/);
    if(!m) throw Error("parse");
    const a=Array(6).fill(0);
    for(const z of m[2].matchAll(/([XY][012])(?:\*\*(\d+))?/g))
      a[(z[1][0]==="Y"?3:0)+Number(z[1][1])]=Number(z[2]??1);
    return [Number(m[1])%25*inv(Number(m[3]??1)%25)%25,a];
  });
  if(terms.length!==236||!terms.every(([c,a])=>a.includes(6)?c%5===1:c%5===0))
    throw Error("not the expected Fermat reduction");
  const mon=Array.from({length:7},(_,d)=>Array.from({length:d+1},(_,a)=>
    Array.from({length:d-a+1},(_,b)=>[a,b])).flat());
  const key=(a,b)=>7*a+b;
  function mul(P,d,l){
    const Q=new Int32Array(49);
    for(const [a,b] of mon[d]){
      const v=P[key(a,b)]; if(!v)continue;
      for(let i=0;i<3;i++){ const k=key(a+(i===0),b+(i===1));
        Q[k]=(Q[k]+v*l[i])%25; }
    }
    return Q;
  }
  const survivors=[],hist={};let trials=0,isotropic=0;
  const M=Array.from({length:3},()=>Array(6).fill(0));
  for(let a=0;a<4;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<6;c++){
    const J=[a,b,c],free=[];
    for(let i=0;i<3;i++)for(let j=0;j<6;j++){
      M[i][j]=Number(j===J[i]);
      if(j>J[i]&&!J.includes(j))free.push([i,j]);
    }
    function step(k){
      if(k<free.length){const [i,j]=free[k];for(let x=0;x<5;x++){M[i][j]=x;step(k+1);}return;}
      trials++;
      for(let i=0;i<3;i++)for(let j=0;j<=i;j++)
        if(M[i].reduce((s,x,t)=>s+x*M[j][t],0)%5)return;
      isotropic++;
      const L=Array.from({length:6},(_,j)=>M.map(r=>r[j]));
      const R=new Int32Array(49);
      for(const [c,E] of terms){
        let P=new Int32Array(49),d=0;P[0]=c;
        for(let j=0;j<6;j++)for(let k=0;k<E[j];k++)P=mul(P,d++,L[j]);
        for(const [a,b] of mon[6]){const k=key(a,b);R[k]=(R[k]+P[k])%25;}
      }
      let bad=0;
      for(const [a,b] of mon[6]){
        const v=R[key(a,b)]; if(v%5)throw Error("not isotropic");
        if(Math.max(a,b,6-a-b)<5&&v)bad++;
      }
      hist[bad]=(hist[bad]??0)+1;
      if(!bad)survivors.push(M.map(r=>r.slice()));
    }
    step(0);
  }
  return {trials,isotropic,hist,survivors};
}
```

The obstruction-support histogram indexed by its nonzero coefficient count is 0:8, 11:8, 12:8, 13:24, 14:62, 15:78, 16:58, 17:44, 18:20, 19:2. The successful cases are exhausted by the listed sign choices. The geometric consequence is about possible plane seeds and their rigidity, not exclusion of other surfaces or a global Hodge result.
