# The triangle mark in all 33,408 period-36 Sierpiński classes

[Hadamard's factorization](hadamard-angry-bird-dyadic-carry-and-sierpinski-cover-factorization.md) counts 33,408 odd coefficient classes over the eight-prime period-36 inventory. For Selfridge's coefficient, no phase needs the triangle term in inclusion–exclusion. Across the whole class space that fails in **5,328** classes, and the triple term is always enough. The exact census, indexed by numbers of single, double and triple phases, is:

```
22,14,0 : 8064
23,12,1 : 4320
23,13,0 : 10656
24,10,2 : 576
24,12,0 : 144
25,8,3 : 432
26,10,0 : 9216
```

There are sixteen possible three-prime types; the three types sharing the (3,7) edge and third prime 19, 37 or 109 each occur 864 times, as does (3,7,73). The marked profile is:

```
3,19,73 : 288
3,37,73 : 288
3,7,109 : 864
3,7,19 : 864
3,7,37 : 864
3,7,73 : 864
3,73,109 : 288
5,19,109 : 144
5,19,37 : 144
5,19,73 : 144
5,37,73 : 144
5,7,109 : 432
5,7,19 : 432
5,7,37 : 432
5,7,73 : 432
5,73,109 : 144
```

The phase triple counts here sum to 6,768 across all classes, counting each class-phase separately. At a phase of multiplicity r, singles minus pairs is r−binom(r,2), 1 at r=1 or 2 but 0 at r=3. Adding binom(r,3) restores 1 uniformly; no fourth-order term is needed.

## Exact replay

The first four guards leave three uncovered cells in one column as in the factorization proof. Guard 73 has nine *active* phases and 64 inactive coefficient residues. Of its 70 ways not to hit the hole, six still choose an active row elsewhere. They must not be collapsed to inactive states when counting triples. At least two of the three cells remain, so assign two distinct late guards to the first two, then give the last its forced phase (three remaining cells) or let it range over all residues (two remaining cells). Deduplicate because several assignments can realize the same tuple. A negative marker means an inactive coefficient residue, with distinct negative markers counted separately; CRT gives a bijection to odd coefficient classes.

```js
const P=[3,5,7,13,19,37,73,109],D=[2,4,3,12,18,36,9,36];
const C=Array.from({length:36},(_,i)=>i);
const stats={},tris={};
for(let a=0;a<2;a++)for(let b=0;b<4;b++)if(b%2!==a)
for(let c=0;c<3;c++)for(let d=0;d<12;d++){
 const U=C.filter(i=>i%2!==a&&i%4!==b&&i%3!==c&&i%12!==d);
 if(U.length!==3)continue;
 for(let g=-64;g<9;g++){
  const R=U.filter(i=>i%9!==g), j=[4,5,7], K=new Set();
  for(let u=0;u<3;u++)for(let v=0;v<3;v++)if(v!==u){
   const z=3-u-v,V=Array(3);V[u]=R[0]%D[j[u]];V[v]=R[1]%D[j[v]];
   const opts=R.length===3?[R[2]%D[j[z]]]:
     Array.from({length:P[j[z]]},(_,i)=>i+D[j[z]]-P[j[z]]);
   for(const x of opts){V[z]=x;K.add(V.join());}
  }
  for(const q of K){
   const [e,f,h]=q.split(",").map(Number),w=[a,b,c,d,e,f,g,h];
   const A=C.map(i=>P.filter((_,j)=>i%D[j]===w[j]));
   if(A.some(v=>!v.length||v.length>3))throw Error("phase");
   const k=[1,2,3].map(z=>A.filter(v=>v.length===z).length).join(",");
   stats[k]=(stats[k]??0)+1;
   for(const v of A)if(v.length===3)tris[v.join(",")]=(tris[v.join(",")]??0)+1;
  }
 }
}
const expected={"26,10,0":9216,"25,8,3":432,"22,14,0":8064,"23,13,0":10656,"23,12,1":4320,"24,12,0":144,"24,10,2":576}, T={"3,7,73":864,"5,7,73":432,"3,7,109":864,"3,73,109":288,"5,19,109":144,"5,7,109":432,"5,73,109":144,"3,7,37":864,"3,37,73":288,"5,19,37":144,"5,7,37":432,"5,37,73":144,"3,7,19":864,"3,19,73":288,"5,7,19":432,"5,19,73":144};
for(const [a,b] of [[stats,expected],[tris,T]])
 if(Object.keys(a).length!==Object.keys(b).length||Object.entries(b).some(([k,v])=>a[k]!==v))
  throw Error("census");
```

This classifies overlap profiles within the divide-36 sector only. It gives no lower bound outside it.
