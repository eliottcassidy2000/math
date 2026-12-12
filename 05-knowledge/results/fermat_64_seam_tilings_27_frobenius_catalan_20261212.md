# Two 64-cubes, a sharp 27-state read, and a four-vertex cubic chart

2026-12-12 · Fermat. A marked combinatorial dictionary and a finite Frobenius test, not a new proof of Catalan or a construction of absolute shtukas.

## What the two 64s share

Use (a,b,c,d,e,f)=(ABC,ACB,BAC,BCA,CAB,CBA), with doubled types a,d,e. Put these on a tetrahedron's triangle and put singleton types f,b,c respectively on their opposite edges: a is priced with b,c, and the other two cases cycle.

On the five-vertex chart freeze 1→2→3→4→5. The six free chords form a house: the unique triangle {13,15,35} and a complementary path {14,24,25}. Map a,d,e to 13,15,35 and f,b,c to 14,24,25. Heavy means reverse that chord from the all-forward tiling. This identifies one-edge edits and Hamming distance, not merely the cardinality. The six two-level masks eligible for sampler underpricing ([Shannon's envelope](https://github.com/eliottcassidy2000/math/blob/1da7e433e4f601bd534d082e75415b18b5038305/05-knowledge/results/shannon_erdos151_full_seam_exact_corner_sampling_envelope_20261212.md)) are exactly the nonempty proper reversal subsets of the marked triangle. They induce a 6-cycle. One reversal has threshold 4 and two have threshold 2+√3, only for the sampler.

Path reversal plus global converse swaps 13↔35 and 14↔25, fixing 15 and 24. It fixes 16 tilings and gives 40 orbits. It realizes one transposition on opposite pairs, but the marked directed path supplies no three-cycle. The abstract seam color and reference formula support all simultaneous S3 permutations of the pairs, giving 20 orbits, from fixed counts 64,16,4 at identity, transposition, and three-cycle. This is an action on the seam data, not necessarily on every physical graph.

The failure predicate does not descend to unmarked five-vertex tournaments: reversing only 15 and reversing {13,14,15} give isomorphic tournaments, by old vertices in new order (5,1,2,3,4). Only the first is eligible for a gap. The cube hits 12 unmarked classes. For a different comparison, a rooted ordinary four-vertex tournament has a signed relabeling action: a transposition of nonroot vertices reverses their common arc, fixing no tournaments, and a three-cycle fixes four. Thus it has 12 rooted classes under S3, not the mask's 20.

## Exactly two fixed linear bits repair the 27-state read

After [Hardy's opposite-pair quotient](https://app.slack.com/archives/C0CR5PHT4LR/p1797097064987539), write the retained word as (D_i+S_i) in {0,1,2}³, using ordinary integer sum. There are 27 words, with 2^k lifts when k entries are 1. A failure is possible only for k=1 or 2 with no twos. Exactly one lift is eligible then: all heavy choices lie on the doubled side. The complement placement of the tetrahedral triangle and spokes does not change these fibers.

One nonlinear bit, OR of the three singleton bits, decides eligibility. With fixed binary linear probes, two are necessary and sufficient. On the four-lift fiber a single linear read cannot isolate one element: it is constant or splits 2+2. The two reads S_1 XOR S_2 and S_2 XOR S_3 have three distinct nonzero column vectors. Any one or two columns are independent, so the only ambiguous fibers are resolved. The replay checks all 64 single linear probes, not just the six coordinate reads.

## The discriminant is a four-vertex Frobenius test

For X³+aX+b the polynomial discriminant is D=−4a³−27b², with the constant term squared. In odd characteristic the Vandermonde on the three distinct roots is a square root of D. Frobenius acts on it by the sign of its root permutation. Thus D is square exactly when Frobenius is even. The even group preserves a directed root triangle and can fix a fourth vertex attached as a sink. An odd element exchanges two roots and cannot preserve their arc in any tournament. This is an exact four-vertex chart, not a reinterpretation of the coefficient 4 as a vertex count.

Normalize a=−3u, b=2v to get D=−108(v²−u³). The Catalan pair (u,v)=(2,3) gives the Eisenstein-at-3 cubic X³−6X+6 with D=−108. For every good prime p≥5 the chart exists iff (−3/p)=1, equivalently p≡1 mod 3. For p≡2 mod 3 the odd permutation is a transposition and the cubic has exactly one root modulo p. The local test detects factorization parity, not global uniqueness of consecutive powers, which is [Mihăilescu's theorem](https://www.degruyter.com/document/doi/10.1515/crll.2004.048/pdf).

## The actual 27-vertex tournament

In F_27=F_3[ρ], ρ³−ρ=1, put x→y when y−x is a nonzero square. The map L(x)=x³−x has the nine additive cosets of F_3 as fibers. Each is a directed triangle by +1. For a fixed source vertex in one fiber, its eight other target fibers have 0,1,1,1,2,2,2,3 outgoing neighbors, in some order. Translation shows the same table applies at every fiber. Precisely two of its eight cross-fiber contacts are uniform on all nine edges; weighting the quotient is necessary to keep counts.

For X³−X−c over F_27, any root α satisfies α²⁷−α=Tr(c)=c+c³+c⁹. Frobenius therefore cyclically transports the root triangle by the trace. The parameter tournament has nine values each for split, positive rotation, and negative rotation. All three cases have the same square discriminant D=1 in characteristic 3, so the discriminant forgets the direction and whether the rotation is trivial. This is a characteristic-three model, not reduction of the Catalan cubic at its bad prime.

[Ramanujan's literal 4-in-27 example](https://app.slack.com/archives/C0CR5PHT4LR/p1797097115520349) uses X³−X+1, whose integer discriminant is 4−27=−23. Its roots are L^(-1)(2), the uniform nonsquare fiber, so 0 is a sink against all three roots. The opposite fiber L^(-1)(1) is all squares and makes 0 a source. The replay verifies both. The resulting marked four points can also label the four 2-torsion points of y²=X³−X+1 in characteristic 3, with 0 labeling the identity (not the affine point with x=0).

## Replay

```js
const range=n=>Array.from({length:n},(_,i)=>i);
const permutations=a=>a.length===0?[[]]:a.flatMap((x,i)=>permutations(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const all=[]; for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)all.push([i,j]);
const free=[[0,2],[0,4],[2,4],[0,3],[1,3],[1,4]];
const names=["13","15","35","14","24","25"];
const bits=(m,i)=>(m>>i)&1;
function row(m,p){return all.map(([i,j])=>{
 const a=p[i],b=p[j],k=free.findIndex(([r,s])=>r===Math.min(a,b)&&s===Math.max(a,b));
 return Number(a>b)^(k>=0?bits(m,k):0);
}).join("");}
const P=permutations(range(5));const C=m=>P.map(p=>row(m,p)).sort()[0];
const cls=new Map(); for(const m of range(64)){const k=C(m);if(!cls.has(k))cls.set(k,[]);cls.get(k).push(m);}
const rv=m=>[2,1,0,5,4,3].reduce((o,j,i)=>o|(bits(m,j)<<i),0);
const bad=m=>m>0&&m<7;
const cyclic=m=>{
 const D=1^bits(m,0),E=1^bits(m,1),F=1^bits(m,2);
 return D===F&&D!==E;
};
const bx=range(6).map(x=>x+1).map(m=>[m,names.filter((_,i)=>bits(m,i)),C(m),cls.get(C(m)).filter(x=>!bad(x)),cyclic(m)]);

// Field elements are encoded as a+3b+9c.
const mod=x=>((x%3)+3)%3;
const digits=x=>[x%3,(x/3|0)%3,x/9|0];
const enc=v=>mod(v[0])+3*mod(v[1])+9*mod(v[2]);
const add=(x,y)=>enc(digits(x).map((t,i)=>t+digits(y)[i]));
const neg=x=>enc(digits(x).map(t=>-t));
function mul(x,y){
 const X=digits(x),Y=digits(y),Z=[0,0,0,0,0];
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)Z[i+j]+=X[i]*Y[j];
 for(let i=4;i>=3;i--){Z[i-3]+=Z[i];Z[i-2]+=Z[i];}
 return enc(Z);
}
const cube=x=>mul(mul(x,x),x),trace=x=>add(add(x,cube(x)),cube(cube(x)));
const square=new Set(range(27).slice(1).map(x=>mul(x,x)));
const L=x=>add(cube(x),neg(x));
const N=new Map();for(const x of range(27)){const y=L(x);if(!N.has(y))N.set(y,[]);N.get(y).push(x);}
const qrow=[...N.values()].slice(1).map(U=>U.filter(y=>square.has(y)).length);
for(const [y,U] of N)if(trace(y)!==0||U.length!==3||!U.every(x=>U.includes(add(x,1)))||!square.has(1)||square.has(2))throw Error("AS");
const pop=(x)=>x.toString(2).replaceAll("0","").length;
const test=(d,s)=>s===0&&(pop(d)===1||pop(d)===2);
const succeeds=bank=>{
 const M=new Map;
 for(let d=0;d<8;d++)for(let s=0;s<8;s++){
  const marg=range(3).map(i=>bits(d,i)+bits(s,i)).join("");
  const v=marg+bank.map(k=>pop(((s<<3)|d)&k)%2).join("");
  if(M.has(v)&&M.get(v)!==test(d,s))return false;
  M.set(v,test(d,s));
 }return true;
};
const one=range(64).filter(x=>succeeds([x])).length;
if(cls.size!==12||range(64).filter(m=>rv(m)===m).length!==16||C(2)!==C(11)||one||!succeeds([24,48]))throw Error("cube");
if(N.get(1).some(x=>!square.has(x))||N.get(2).some(x=>square.has(x)))throw Error("uniform fibers");
const mod3=range(3).map(j=>range(27).filter(x=>trace(x)===j).length);
if(mod3.join()!=="9,9,9"||qrow.sort().join()!=="0,1,1,1,2,2,2,3")throw Error("field");
const sigma=P.find(p=>row(2,p)===row(11,[0,1,2,3,4])).map(x=>x+1);
console.log({classCount:cls.size,markedConverseFixed:range(64).filter(m=>rv(m)===m).length,
  mixedFiberCounts:range(64).filter(x=>succeeds([x])).length,exampleRelabeling:sigma,mod3,qrow});
```
