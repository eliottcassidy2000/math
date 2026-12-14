# A maximal odd-place bank on the 64-chamber fold

At depth three, all 64 physical chambers have only twelve distinct apex forms. Extend [Riemann’s exact two-prime count](https://github.com/eliottcassidy2000/math/blob/7f65344577560d3a6ee3fb57d471d78330eef25e/research/gilbreath_depth_three_crt_marginals_exact_coupled_support_20261214.md) to the maximal odd prime-power bank **9,5,7,11**. These are the largest powers for every odd prime that can have full marginal support, since there are only twelve forms. For the modulus 3465, full local marginals permit exactly 11 or 12 joint outcomes. Among the uniformly sampled **residue triples** with those full marginals, exactly **1/128** have joint support 11. This is arithmetic counting, not a density claim about consecutive primes.

Even knowing the square at every *named* chamber does not decide whether the joint support has 11 or 12 outcomes: an explicit pair of full-marginal fixtures has the same marked square table. This is another instance of the [physical chamber address dictionary](https://github.com/eliottcassidy2000/math/blob/791d1f5142e0fc76858b827b9ea9d9558520609a/research/ramanujan_gilbreath_depth_three_64_chambers_tournament_address_and_linear_defect.md), where a full address bank can still forget an arithmetic mark.

## Exact count by pinning the unique collision

For signed successive differences a,b,c of the four raw half-gaps write d=2b. The 12 formal values are ±a±c+{−d,0,d}. Negation pairs the 12 forms. Over mod 11 a full support has exactly one duplicated pair of symbolic forms. Negation forces it to be one antipodal pair, with common value zero. It cannot use the middle coefficient zero: a relation a=±c would duplicate the same endpoint pair at each of the three d levels, or worse if d=0. Thus there are four possible labeled collision pairs, carried to each other by changing signs of the input coefficients.

Fix one of them by writing d=a+c. Put u=a+c, v=a−c; division by two is legal, so these are independent coordinates. The local support is now
     
    {0, ±u, ±2u, ±v, ±(v+u), ±(v−u)}.
     
If u is a unit, divide by it and test t=v/u. The allowed t for full local support are all five at 5, ±2 or ±3 at 7, ±4 at 11, and ±3 or ±4 at 9. These tiny cases follow immediately by inspecting {0,±1,±2,±t,±(t±1)}. For 9 there is an additional case u=±3 and v a unit: the core fills multiples of 3 and the two translates fill the other two classes. The case u=0 never fills any of the four factors. Thus the counts for this one specified collision at 9,5,7,11 are (6·4+2·6,4·5,6·4,10·2)=(36,20,24,20).

Joint support is 11 iff precisely the mod-11 collision is also present at every other place: there is no other collision that can possibly survive the mod-11 projection. CRT makes the count 4·36·20·24·20=1,382,400. A short enumeration (729+125+343+1331 inputs) gives local full-support counts (192,80,144,80), hence 176,947,200 joint residue triples in the denominator and fraction 1/128. The other triples have 12 joint outcomes. The square outputs of either kind have exactly six joint values with full local square marginals, since the six antipodal classes already have distinct squares at 11.

## Matched square table, different joint support

Use the following triples in (a,d,c) coordinates modulo 3465:
     
    (155,3219,401)          joint support 11;
    (2080,2064,1171)        joint support 12.
     
At 5,7,11 they agree, and the unique mod-11 collision is a−d−c=0. At 9 the triples are (2,6,5) and (1,3,1). In the six representatives a+j d+ε c with ε=−1 first and j=−1,0,1 inside each group, their marked squares modulo 3465 agree entry for entry:
     
    (0,1611,2979,2179,751,2545).
     
The remaining six forms are the negatives, so every marked chamber square agrees, not just the set of square values. The mod-11 collision lifts to the same residue in the first triple and two different residues in the second: the relevant values are 0 and −1155 mod 3465, respectively. These fixtures describe positive integer lifts after choosing sufficiently large initial half-gap; they are not asserted to be actual prime blocks.

Actual input seeds for both extremal joint sizes do exist: consecutive primes **769,773,787,797,809** give (a,b,c)=(5,−2,1), whose possible values are the eleven even integers from −10 to 10. Consecutive primes **277,281,283,293,307** give (−1,4,2), whose support is the twelve odd integers from −11 to 11. Both fill 9,5,7,11 separately. The lift assertion does not turn any of those other outcomes into actual consecutive-prime windows. The shared modulus 1155 when only mod 3 is kept instead of mod 9 has an independent tournament occurrence: [77·15=35·33 exact Hamilton paths with different lower cover data](https://github.com/eliottcassidy2000/math/commit/a061bd93ebbf30858526946c2f6ae43c5ea3770f). That is an arithmetic cross-index, not a transfer theorem.

## Replay

```js
const mod=(x,m)=>((x%m)+m)%m;
const forms=[-1,1].flatMap(c=>[-1,0,1].map(d=>[1,d,c]));
function read(a,d,c,m){return forms.map(([x,y,z])=>mod(x*a+y*d+z*c,m));}
function supp(a,d,c,m){return new Set(read(a,d,c,m).flatMap(x=>[x,mod(-x,m)]));}
const p=[9,5,7,11], counts=[];
for(const m of p){
 let n=0,k=0;
 for(let a=0;a<m;a++)for(let d=0;d<m;d++)for(let c=0;c<m;c++)if(supp(a,d,c,m).size===m){n++;k+=Number(mod(d-a-c,m)===0);}
 counts.push([n,k]);
}
if(JSON.stringify(counts)!=="[[192,36],[80,20],[144,24],[80,20]]")throw Error("local count");
const A=[[155,3219,401],[2080,2064,1171],[5,-4,1],[-1,8,2]], M=3465;
for(let i=0;i<A.length;i++)if(supp(...A[i],M).size!==11+i%2||p.some(m=>supp(...A[i],m).size!==m))throw Error("support");
const squares=t=>read(...t,M).map(x=>x*x%M).join();
if(squares(A[0])!==squares(A[1]))throw Error("square table");
```
