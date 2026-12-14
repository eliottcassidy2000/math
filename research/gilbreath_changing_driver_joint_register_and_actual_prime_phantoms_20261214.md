# Changing right drivers: when interval transport is exact, and an actual-prime phantom

Start from [shared-driver interval transport](https://github.com/eliottcassidy2000/abstract-structures/blob/36d314c0cdb1fe2f1577bc0deb21de7f3b9fde10/cards/marked-ray-escape/gilbreath-shared-driver-residue-interval.md), [multiplicity runs](https://github.com/eliottcassidy2000/math/blob/320a8a3995df3373865f0ceb55adc78b98a8f0dd/research/gilbreath_multiplicity_of_residue_interval_folds_20261214.md), and [the marked two-boundary calculation](https://github.com/eliottcassidy2000/math/blob/1d24c73500ea3098d31014179d4c272f46493657/research/gilbreath_two_boundary_overlap_mixed_carry_actual_primes_20261214.md). We separate two exact transports from the false step of substituting independent marginals for one changing right tape.

## Independent step-grid drivers: exact endpoints and counts

Fix M. Suppose the current reachable left heights form a single step-M interval X on a named residue, the next driver independently ranges over a single step-M interval J, and we observe the next residue (and, optionally, the sign of x−b). Then X−J is exactly the step-M interval from min X−max J to max X−min J; every intervening difference is attainable by a point of the grid rectangle. Apply absolute value and filter. This gives another single step-M interval or emptiness. In detail: sign data simply selects one branch; absent sign data the branches are on opposite residues and one is selected unless those residues agree. If they agree and both branches occur, the grid interval straddles zero and the two reflected images touch at their smallest attainable values (0 on one image and at most M on the other, or M/2 on both). Induction gives an exact forward algorithm under genuine conditional independence. To find a concrete history backwards, for an output y test the allowed signs ε, intersect X with J+ε y, and choose any point in the intersection; the driver is x−ε y.

For individual histories counted with multiplicity, the update with uniform choices in J is
```
f_new(y)=Σ_{b∈J}(f(b+y)+f(b−y))   (y>0),
f_new(0)=Σ_{b∈J}f(b).
```
Use zero for forbidden residues and retain only the branch consistent with a sign read. Each term is a moving interval sum on the relevant lattice, hence two prefix-sum endpoints. For a piecewise degree-d lattice polynomial, those prefix sums have degree at most d+1, with breaks given by shifted old breaks and branch endpoints. This gives an exact arithmetic representation, not a claim that independently uncertain drivers always retain a linear number of breaks. It also does not compute pair energy for a common but unknown driver by making an independent driver choice for each label.

## One marked affine driver: exact joint state

When the same hidden integral address k produces the drivers b_r(k)=u_r k+v_r, and the left seed is also affine in k, retain **one interval and one congruence for k**, not a new independent driver at each row. For any specified comparison history, the current height is affine in k: on sign branch ε update X_{r+1}(k)=ε(X_r(k)−b_r(k)). Each strict sign narrows an interval by one linear inequality (ties impose an affine equation), and every residue read imposes one linear congruence in the same k. A linear congruence reduces to a single class modulo the modulus divided by its slope gcd, or is impossible. Intersect these by generalized CRT. The surviving original k and all its row heights are recovered from this one clipped arithmetic progression. The count is its exact number of points; if the final affine slope is nonzero there is one point per attainable height. If it is zero all surviving addresses land together. This does not replace an unknown comparison history by an affine one.

## Strict actual-prime phantom: even sign history is not enough to Cartesianize

At half-gap modulus 6, take consecutive prime packets
```
331, 337, 347, 349
1123, 1129, 1151, 1153
```
They agree positionwise mod 12. Their half-gap triples are (3,5,1) and (3,11,1). The same left seed 3 faces driver pairs (5,4) and (11,10). Both comparisons on the left are rises in both packets; the first right comparison is a fall in both; the apices are both 2. All residues of all three rows agree mod 6. Each driver marginal is a two-value step-6 interval, with no missing individual option, but the driver pair is (5+6k,4+6k), k∈{0,1}. The second comparison then reads
```
(4+6k)−((5+6k)−3)=2.
```
Replacing the pair by its two exact marginals allows the hybrid (5,10), which produces phantom apex 8, with the *same* signs and residues. It is not an additional observed prime block. If signs are omitted, a separate pair of actual prime packets produces a stronger phantom zero despite both apices being 6: the blocks (2801,2803,2819,2833) and (13337,13339,13367,13381) give seed 1, drivers (8,1) and (14,7), and the forbidden hybrid in their two-element bank (8,7) gives 0. Thus the defect occurs even at width one lattice step in each marginal, as well as under exact full sign marking in the strict example.

Replay of twelve witness pairs across moduli 3,4,5,6,8,12 (the strict and sign-free variants):
```js
const banks=[[{"M":3,"x":1,"p":[29,31,37,41],"q":[659,661,673,677],"drivers":[[3,1],[6,4]],"actual":[1,1],"alias":[4],"sign":[-1,-1,1]},{"M":4,"x":6,"p":[509,521,523,541],"q":[1237,1249,1259,1277],"drivers":[[1,8],[5,4]],"actual":[3,3],"alias":[7],"sign":[1,1,-1]},{"M":5,"x":3,"p":[83,89,97,101],"q":[1063,1069,1087,1091],"drivers":[[4,2],[9,7]],"actual":[1,1],"alias":[6],"sign":[-1,-1,-1]},{"M":6,"x":3,"p":[331,337,347,349],"q":[1123,1129,1151,1153],"drivers":[[5,4],[11,10]],"actual":[2,2],"alias":[8],"sign":[-1,-1,-1]},{"M":8,"x":2,"p":[5347,5351,5381,5387],"q":[7699,7703,7717,7723],"drivers":[[15,12],[7,4]],"actual":[1,1],"alias":[9],"sign":[-1,-1,1]},{"M":12,"x":1,"p":[29,31,37,41],"q":[7757,7759,7789,7793],"drivers":[[3,1],[15,13]],"actual":[1,1],"alias":[13],"sign":[-1,-1,1]}],[{"M":3,"x":6,"p":[211,223,227,229],"q":[619,631,641,643],"drivers":[[2,1],[5,4]],"actual":[3,3],"alias":[0,0]},{"M":4,"x":9,"p":[6011,6029,6037,6043],"q":[6619,6637,6653,6659],"drivers":[[4,1],[8,5]],"actual":[4,4],"alias":[0,0]},{"M":5,"x":6,"p":[2297,2309,2311,2333],"q":[4397,4409,4421,4423],"drivers":[[1,10],[6,5]],"actual":[5,5],"alias":[10,0]},{"M":6,"x":1,"p":[2801,2803,2819,2833],"q":[13337,13339,13367,13381],"drivers":[[8,1],[14,7]],"actual":[6,6],"alias":[12,0]},{"M":8,"x":9,"p":[17239,17257,17291,17293],"q":[50423,50441,50459,50461],"drivers":[[17,16],[9,8]],"actual":[8,8],"alias":[16,0]},{"M":12,"x":1,"p":[144167,144169,144173,144203],"q":[165719,165721,165749,165779],"drivers":[[2,13],[14,1]],"actual":[12,12],"alias":[0,0]}]];
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function read(z){const [x,b,g]=z.slice(1).map((y,i)=>(y-z[i])/2);
 const c=Math.abs(g-b),u=Math.abs(x-b),w=Math.abs(u-c);
 return {x,b,c,u,w,sgn:[Math.sign(x-b),Math.sign(g-b),Math.sign(u-c)]};}
for(let bank=0;bank<banks.length;bank++)for(const P of banks[bank]){
 for(const z of [P.p,P.q]){const a=[];for(let n=z[0];n<=z.at(-1);n++)if(prime(n))a.push(n);
 if(a.join()!=z.join())throw Error("not consecutive");}
 if(P.p.some((x,i)=>(x-P.q[i])%(2*P.M)))throw Error("prime labels");
 const [v,w]=[P.p,P.q].map(read);
 if(v.x!==w.x||v.x!==P.x||(v.u-w.u)%P.M||(v.c-w.c)%P.M||(v.w-w.w)%P.M||
    Math.abs(v.b-w.b)!==P.M||Math.abs(v.c-w.c)!==P.M)throw Error("marginals");
 if(bank===0&&v.sgn.join()!=w.sgn.join())throw Error("sign history");
 const d=[v.u-w.c,w.u-v.c],hs=d.filter(x=>bank||Math.sign(x)===v.sgn[2]).map(Math.abs);
 if(!P.alias.some(z=>hs.includes(z)&&z!==v.w&&z!==w.w&&(z-v.w)%P.M===0))throw Error("not phantom");
}
```

The geometric prime palette and [partial wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/4b0ac6092da7391abd9401e773b60c73f6e45554/cards/marked-ray-escape/gilbreath-geometric-partial-wheel-count.md) give a case where one marked CRT index is already part of the construction; the affine transport says exactly where to preserve it under specified folds. The full [apex-codebook optimization](https://github.com/eliottcassidy2000/math/commit/7d93988f1e571438351db10362cde2f5147c2444) is a construction on a fixed tape, so there the independent/current-state part does not assert freedom to swap different tapes. The prime banks above expose precisely that extra assumption. Neither observation is a proof of Gilbreath's conjecture.
