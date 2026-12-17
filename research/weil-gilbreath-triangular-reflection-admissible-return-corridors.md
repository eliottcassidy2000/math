# A triangular reflection gives a smaller, faster all-prime return carrier

The [29-address return carrier](https://github.com/eliottcassidy2000/math/blob/3aae1988b9eb13a9dea1bd676252c87b5cfe7fee/research/gilbreath-29-site-carrier-full-return-language.md) achieves a rate just above 1.1892 per sign. A triangular-number construction gives a **16-address** carrier of span **49**, with exact rate **1.2013612243…**. It passes every local prime test, and every return lifts to a strictly positive constant next row. Realization as an exact consecutive-prime block remains conditional, as in the [CRT preblocking argument](https://github.com/eliottcassidy2000/math/blob/1a3755526848d687c1378fb819140246201089c0/research/weil-gilbreath-two-return-tiles-survive-every-finite-odd-wheel.md).

## The mirrored triangular family and its prime tests

Let T_i=i(i+1)/2 and D=k². Start at (x,y)=(0,0) and use k plus signs followed by k minus signs in (x,y)→(x+y,y+σ). The route reaches (D,0) and visits the carrier

    {T_i:0≤i<k} ∪ {D−T_i:0≤i<k}.

The two shelves adjoin 4 and D−4 to this set. This is a staircase construction: the two velocities are summed along reflected triangular paths, while the old {0,1,3,4} branching corridor remains at one end.

For every k≡7 mod 1365 this enlarged carrier omits at least one residue modulo every odd prime. In fact, the triangular residues lie in the preimage of the squares by x↦8x+1. A location x missed by both full triangular sets corresponds to nonzero nonsquares a=8x+1 and b=8(D−x)+1 with a+b=c=8D+2. When c≠0 the exact number of such ordered pairs is

    [p−2+2χ(c)−χ(−1)]/4,

where χ is the Legendre symbol. Expand (1−χ(a))(1−χ(c−a))/4 for a≠0,c and use Σχ(a(c−a))=−χ(−1); this last sum follows by completing the square and counting (u−v)(u+v) equal to a fixed nonzero field element. When c=0 and −1 is a square the number is (p−1)/2; when −1 is a nonsquare c cannot be zero because c=2(4k²+1). Thus for p≥17 at least three locations are missed before adjoining 4 and D−4, so at least one remains. Directly reducing the full triangular residue sets plus the two extra sites gives these valid classes of k at the smaller primes:

    p=3:  ±1        p=5: ±2        p=7: 0,±2
    p=11: all      p=13: nonzero.

In particular k≡7 modulo 3·5·7·13=1365 works. An odd starting shift handles 2, and arbitrary local shifts for the finitely many small odd primes may be combined by CRT. This is ordinary prime-tuple admissibility, not a single integer representative avoiding all prime factors.

## Exact 16-address language at k=7

The carrier is

    0,1,3,4,6,10,15,21,28,34,39,43,45,46,48,49.

Use position pairs (a,b) with transfer (a,b)→(b,2b−a±1), first-return base (0,0), and weight t per four signs. The recurrent graph at this base has 38 states and 44 arcs. The local primitive return sum is t/(1−t), from the two original shelves. The far route through the triangular bridge contributes

    t^7/(1−t) · 1/[1−t²/(1−t)²] = t^7(1−t)/(1−2t).

To see the factor, compress deterministic stretches. The first far passage travels
(0,0)→(0,1)→(1,3)→(46,48)→(48,49)→(49,48)→(48,46)
in lengths 1,1,10,1,2,1, then returns through (3,1),(1,0),(0,0) in lengths 10,1,1. A four-step loop in the far right shelf can repeat freely before arriving at (48,46), giving 1/(1−t). From (48,46) one may instead make an eight-step excursion through the far left shelf (46,45),(45,46), then cross back through (46,48) and the far right shelf. It includes independently repeatable four-step shelf loops on both sides. Its generating function is t²/(1−t)². Repeating these excursions explains the second geometric factor.

Summing primitive pieces gives the full return series

    (1−t)(1−2t) / [(1−2t)²−t^7(1−t)²].

The first coefficients are 1,1,2,4,8,16,32,65,131,265. The positive dominant singularity solves 1−2t=t^(7/2)(1−t), at t=0.48007109572…, giving the stated growth per sign. The pole is simple; the primitive coefficients are nonnegative and include a length-one term, excluding another pole on that circle by strictness in the triangle inequality away from the positive axis.

## Replay and positive lift

The following checks the entire compressed graph, including the signed-debt potential. Address parity here is the depth parity of the path, not numerical parity of x. For any odd Q≥3, use starting half-gap 7Q and signed increments σ_i(1+Q·1_[i odd]). The potential H gives odd-step signed debt, and the ordinary signed sum is y. Thus all half-gaps stay between 3Q−7 and 10Q+7 and end at the starting value. The absolute increments alternate 1,1+Q, making every next cell Q>0. The Q-residues of the candidate prime sites are twice the carrier plus a CRT shift.

```js
const S=[0,1,3,4,6,10,15,21,28,34,39,43,45,46,48,49];
const V=S.flatMap(a=>S.map(b=>[a,b])),I=new Map(V.map((v,i)=>[v.join(),i])),s=I.get("0,0");
const E=V.map(([a,b])=>[-1,1].map(z=>[I.get([b,2*b-a+z].join()),z]).filter(([j])=>j!==undefined));
const R=V.map(()=>[]);E.forEach((es,i)=>es.forEach(([j])=>R[j].push(i)));
function reach(out){const q=[s],u=new Set(q);for(const i of q)for(const j of out(i))if(!u.has(j)){u.add(j);q.push(j);}return u;}
const back=reach(i=>R[i]),W=[...reach(i=>E[i].map(([j])=>j))].filter(i=>back.has(i));
const live=new Set(W),F=E.map(es=>es.filter(([j])=>live.has(j))),inD=F.map(()=>0);
W.forEach(i=>F[i].forEach(([j])=>inD[j]++));
if(W.length!==38||W.reduce((n,i)=>n+F[i].length,0)!==44)throw Error("size");
const cut=new Set(W.filter(i=>i===s||inD[i]!==1||F[i].length!==1));
const arcs=W.filter(i=>cut.has(i)).flatMap(i=>F[i].map(([j])=>{
  let l=1;while(!cut.has(j)){l++;j=F[j][0][0];}return V[i].join()+">"+V[j].join()+":"+l;
}));
const expected="0,0>0,1:1|0,1>1,0:2|0,1>1,3:1|1,3>3,4:1|1,3>46,48:10|1,0>0,0:1|3,4>4,3:2|4,3>3,1:1|4,3>3,4:2|3,1>1,0:1|46,48>48,49:1|48,49>49,48:2|49,48>48,46:1|49,48>48,49:2|48,46>3,1:10|48,46>46,45:1|46,45>45,46:2|45,46>46,45:2|45,46>46,48:1";
if(arcs.sort().join("|")!==expected.split("|").sort().join("|"))throw Error("arcs");
const H=new Map([[s,0]]),P=new Map([[s,0]]),q=[s];
for(const i of q)for(const [j,z] of F[i]){
  const h=H.get(i)+P.get(i)*z,p=1-P.get(i);
  if(!H.has(j)){H.set(j,h);P.set(j,p);q.push(j);}
  else if(H.get(j)!==h||P.get(j)!==p)throw Error("debt");
}
if(q.length!==38||Math.min(...H.values())!==-4||Math.max(...H.values())!==3||
  W.some(i=>Math.abs(V[i][1]-V[i][0])>7))throw Error("range");
```

This uses three distinct mechanisms: the reflected triangular staircase supplies a new carrier; the [minimal four-address handoff](https://github.com/eliottcassidy2000/math/blob/66b82b2cc98e3feba270e84fb2a29b408d6fe021/research/weil-gilbreath-minimal-branching-wheel-carrier.md) survives at both ends; and the [rooted trace cut code](https://github.com/eliottcassidy2000/math/blob/4a4913a5531c24b8aa9029a97034142a98e39cfb/05-knowledge/results/kaczynski_rooted_fourth_trace_cut_code_20261212.md) supplies the endpoint-potential viewpoint for exact weighted returns. The result strengthens the local-wheel obstruction; it does not improve a uniform actual-prime run bound or the leading-column theorem.
