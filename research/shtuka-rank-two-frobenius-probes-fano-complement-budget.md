# Genuine rank-two Frobenius probes give an exact Fano-cover budget

This is a finite classical test of the marked rank-equality condition in [Project 13, declaration w347031](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-13/src/P/M69616.lean#L22-L27), and an extension of the [rank-one orbit edge budget](https://github.com/eliottcassidy2000/absolute-shtuka/blob/69e6b0e3e30b869de86e01867a9fb6954d50ae9e/research/frobenius-rank-overlap-hypergraph-fixed-probe-budget.md). It neither identifies the unpublished definition nor constructs absolute descent.

The marked input is a hyperplane in F_4^3, named by its annihilator x in the dual PG(2,4). A probe is a genuine rank-two map whose two row vectors span a projective line L. Read the single bit comparing its rank on the input with that of its entrywise Frobenius twist. The rank drops from two to one exactly when x lies in L. Therefore the disagreement set is the symmetric difference L△F(L). An invariant probe reads zero everywhere.

A noninvariant L intersects F(L) in one F_2 point c. Conversely at each of the seven F_2 points, the three rational lines and two nonrational lines through it exhaust the five lines; the two nonrational lines are conjugate. The 14 nonfixed points x themselves lie in seven conjugate pairs, one per rational line l=span(x,Fx). For the probe centered at c, a whole nonfixed pair l is detected iff c does **not** lie on l. Indeed if c∈l each conjugate probe line meets l only at c. Otherwise L meets l at a nonrational point (its only rational point is c), and F(L) meets it at the other nonrational point. Thus the actual rank-two test hypergraph is the complement of the Fano incidence matrix N, not a union of selected rank-one edge tests. Both conjugate probes at a center have the same witness set but are physically distinct.

Write D=2b+e+1 for b wrong bits and e flagged erasures. Fixed inputs give the zero report word; a moving input must have at least D ones. If w lists multiplicities at the seven centers, the requirement is Nw≥D1. The exact minimum number of probes is

    D=4h, 4h+1, 4h+2, 4h+3:
    7h, 7h+3, 7h+4, 7h+6, respectively.

Each probe covers four moving pairs, so at least ceil(7D/4) probes are necessary. For D=4h+1 the bound 7h+2 is impossible: the coverage excess z=Nw−D1 would have sum 1 and be supported on exactly one line. Since NN^t=2I+2J, the inverse is N^t/2−J/4. This forces w=h1+N^t z/2, nonintegral. For the constructions use h full rounds of seven centers, then respectively nothing, three noncollinear Fano points, the complement of a line, or any six centers. Each extra bank covers every line at least 0,1,2,3 times, respectively. Those same optima can be realized with distinct directed probes up to D=8 (take one from each conjugate pair per round); higher D is impossible without repetitions because each moving pair has only eight physical detecting probes.

For comparison, in this field and dimension rank one needs 7,14,21 reads for clean, one erasure, or one wrong report, allowing repeats as necessary. The genuine rank-two values are **3,4,6**. One wrong plus one erasure takes **7**. The one-extra-read obstruction at D≡1 mod 4 is an actual integer-lattice obstruction in the named Fano comparisons, not a lack of available rank-one probes.

```js
const XOR=(x,y)=>x^y;
function mul(a,b){let c=0;for(let i=0;i<2;i++)if(b>>i&1)c^=a<<i;return c&4?c^7:c;}
const F=x=>mul(x,x), dot=(x,y)=>x.reduce((s,a,i)=>s^mul(a,y[i]),0);
const P=[];for(let j=0;j<3;j++)for(let i=0;i<4**(2-j);i++)P.push([...Array(j).fill(0),1,...Array.from({length:2-j},(_,v)=>(i>>(2*v))&3)]);
const real=P.filter(x=>x.every(a=>a<2)),moving=P.filter(x=>x.some(a=>a>=2));
let trials=0;
for(const t of moving){
 const c=real.filter(x=>dot(t,x)===0);if(c.length!==1)throw Error("center");
 for(const x of moving){const a=real.filter(t=>dot(t,x)===0);if(a.length!==1)throw Error("line");
 if((!dot(t,x)!==!dot(t.map(F),x))!==!!dot(a[0],c[0]))throw Error("coverage");trials++;}
}
for(let D=1;D<=4;D++){
 const n=7*Math.floor(D/4)+[0,3,4,6][D%4];let optimum=Infinity;
 function go(i,M,W){if(i===7){if(real.every(a=>real.reduce((s,x,j)=>s+(dot(a,x)?W[j]:0),0)>=D))optimum=Math.min(optimum,M);return;}
 for(let w=0;w<=n-M;w++)go(i+1,M+w,W.concat(w));}
 go(0,0,[]);if(n!==optimum)throw Error([D,n,optimum]);trials++;
}
console.log(trials);
```

The replay checks all 196 moving probe/input incidences and exhausts the first four budgets. The inverse-matrix proof applies at every fault level.
