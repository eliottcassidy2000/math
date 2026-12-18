# The tenfold Pell twist has four sharp signed exponent classes

Extend [Littlewood's 144/1440 Pell-frieze analysis](https://github.com/eliottcassidy2000/math/blob/3b4fb21f6583bc5e8b6de895555f10c8f6b79d0f/research/littlewood-collatz-pell-frieze-144-and-1440-signed-marks.md). Write u+r√2=(3+2√2)^j, j≥1, and put S=10r². Let 3x+1=2^a y with x,y positive odd. For the signed mark S=x+e y, where e=+1 gives the sum and e=−1 the drop, put D=2^a+3e. Apart from the ever-present two-halving drop (D=1), the entire exponent sieve collapses to
```
sum:             a = 3 or 6 mod 12;
nontrivial drop: a = 5 or 8 mod 12.
```
Each class is attained infinitely often on the Pell rail: a=3,6 for the sum, and a=5,8 for the drop. This is a classification of the possible residue classes, not a claim that every exponent within those classes works.

## Two simultaneous quadratic characters

A necessary and sufficient divisibility for an integral candidate y is D | 30r²+1 (then y=(30r²+1)/D). Except for D=1, a≥3: a=1 in the sum would give D=5, a=2 would give 7, and a=1 in the drop is impossible for a positive drop. Since r is even, any resulting positive endpoints are odd and the valuation a is exact. In every listed exponent witness positivity is automatic for j≥1 once divisibility holds.

The Pell relation implies 15u²≡14 mod D. Therefore
```
(30r)^2 ≡ −30  (mod D),
(15ur)^2 ≡ −7  (mod D).
```
No factor 2,3,5 can divide D for a candidate; a factor 7 would require r²≡3 mod 7, impossible. Both symbols (-30/D) and (-7/D) are therefore +1 even if D is composite. Quadratic reciprocity gives (-7/D)=(D/7). For the sum the three possible D residues by a mod 3 are 4,5,0, so only a≡0 mod3 works. For a nontrivial drop the residues are 5,6,1, so only a≡2 mod3 works.

Next (-30/D)=(-2/D)(3/D)(5/D). At a≥3 the (-2/D) sign is + for sums (D≡3 mod8) and − for drops (D≡5 mod8). The (3/D) sign is negative for even a and positive for odd a on the sum rail, the reverse on the drop rail. The mod-5 check gives the permitted exponent classes 2,3 mod4 for sums and 0,1 mod4 for drops. Combining with the mod-3 test proves the stated four classes.

## Exact receipts

Iterate the invertible recurrence r_(j+2)=6r_(j+1)−r_j modulo D, starting at r_0=0,r_1=2. The first two sum classes were already realized by Littlewood. The two drop classes have the following sharp periods and complete phase lists:
```
a=5,  D=29:  period 10, phases 2,3,7,8;
a=8, D=253:  period 132, phases 7,29,37,59,73,95,103,125.
```
For example the rung-2 a=5 drop is 1589→149 and the ordinary rung-2 unscaled drop is 577→433. The permitted exponent 17 has no phase, while admissible representatives further out are sum exponents 15 and 18 and drop exponent 20. Thus the Jacobi test is useful but not an equivalence for individual exponents. In particular keeping both characters rather than one is exactly the operation that reduces the twelve exponent labels to the four signed classes.

```js
function scan(a,e){
 const D=2**a+3*e;let r=0,s=2,j=0,pass=[];
 do{if((30n*BigInt(r)**2n+1n)%BigInt(D)===0n)pass.push(j);
 [r,s]=[s,((6*s-r)%D+D)%D];j++;}while(r!==0||s!==2);
 return [j,pass];
}
const expected=[
 [3,1,12,[1,5,7,11]], [6,1,68,[16,18,50,52]],
 [5,-1,10,[2,3,7,8]], [8,-1,132,[7,29,37,59,73,95,103,125]],
 [15,1,32772,[2209,14177,18595,30563]],
 [18,1,262148,[19524,111550,150598,242624]],
 [17,-1,11124,[]], [20,-1,1048574,[94607,429680,618894,953967]]
];
for(const [a,e,n,w] of expected)if(JSON.stringify(scan(a,e))!==JSON.stringify([n,w]))throw Error(a);
```

This is a theorem about named edges and orientations, not a descent argument for all seeds. The [144→1440 return sidecar](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-144-1440-phase-return-commutator-odd-wheel.md) tests a different arithmetic object: full affine cycle closure rather than a prescribed drop or sum.

## An actual Pell-orbit veto beyond the two characters

Prime 1451 distinguishes a possible quadratic solution from a reachable Pell state. Both −30 and −7 are squares mod 1451, and the coupled stationary congruences \(30r^2=-1,15u^2=14,u^2-2r^2=1\) therefore have solutions there. But the named Pell orbit has period 484 and no passing r. Because 2 has order 1450 mod 1451 and reaches −3 at exponent 97 and +3 at exponent 822, the entire sum class a≡97 mod1450 and drop class a≡822 mod1450 are killed. Their first intersections with the mod-12 sieve are a=7347 for a sum and a=8072 for a drop. This is a veto not implied by the two individual quadratic-character requirements at that prime; it does not say that other prime factors of those large denominators pass the character tests.

```js
for(const [e,a] of [[1,97],[-1,822]]){
 const p=1451;let x=1,j=0,hit=-1;
 do{if(x===(p-3*e)%p)hit=j;x=2*x%p;j++;}while(x!==1);
 if(j!==1450||hit!==a)throw Error('dyadic order');
}
const sq=new Set(Array.from({length:1451},(_,j)=>j*j%1451));
if(!sq.has(1421)||!sq.has(1444))throw Error('characters');
let r=0,s=2,j=0;
do{if((30*r*r+1)%1451===0)throw Error('Pell phase');[r,s]=[s,(6*s-r+1451)%1451];j++;}while(r||s!==2);
if(j!==484)throw Error('Pell period');
```
