# Exact language of the top two Gilbreath reset branches

**Proved for the two-choice integer model.** Extend the [signed Pascal update for the top two candidates](https://github.com/eliottcassidy2000/math/blob/323c745f85295c4246d05111042bf3d74f791ba4/research/gilbreath-upper-reset-append-pascal-slack-dynamics.md#an-exact-uncertainty-band-for-arbitrary-choices-between-the-top-two-endpoints) and the [upper-only Fermat rail](https://github.com/eliottcassidy2000/math/blob/b89f2d716ac9724100114a019500e7e29ade3f49/research/ramanujan-gilbreath-top-reset-pascal-fermat-rail.md). Starting at the authentic seed (2,3), at step k choose S+1 for bit w_k=1 and S−1 for w_k=0. The initial lower choice just repeats 3, so take w_1=1 for strictly increasing rails. Here S is the sum of the current whole right edge, not just its last entry.

A word preserves the **whole** reset interval after every append iff
1. it does not begin `110);
2. w_(j+2) ≥ w_j for every j≥2 for which both bits exist.

The theorem also covers the formal words with w_1=0, allowing repeated endpoints. In particular, any infinite certificate-preserving control is eventually constant or alternating. After the first bit, each parity class turns on at most once. Exactly **1+floor(n²/4)** length-n strictly increasing controls preserve the whole interval at every step. Separately, the longest strictly increasing *all-prime* trail, even without demanding completeness, is uniquely **2,3,5,7,11,19**. Its next two candidates are 33 and 35, both composite. The actual prime tape leaves the two-choice family earlier, at 13.

## Exact update and necessity

Write x_0,x_1,… for the current even drivers divided by 2, ordered from the wall outward. From the two top candidates, all even-driver folds subtract, with the last even parent equal to 2 or 0. So both choices give apex 1, even if the old or new edge fails the full-interval test. The exact next vector is x'_i=w_k+Σ_(j<i)x_j. Starting from the empty vector at (2,3), Pascal summation gives

    x_i(k) = Σ_(r=0)^i binom(i,r) w_(k−r),    0 ≤ i ≤ k−1.

The suffix slacks are d_i(k)=1+Σ_(l<i)x_l(k)−x_i(k). At i=2 their value is 1+w_k−w_(k−1)−w_(k−2), so the initial word 110 fails at k=3. At i=3 their value is 1+2w_k−2w_(k−2)−w_(k−3). Thus a 1 at index j≥2 followed two steps later by 0 forces a negative slack at step j+2.

## Sufficiency: each parity activation pays its own slack

For i≥1 the coefficient of w_(k−r) in d_i(k)−1 is binom(i,r+1)−binom(i,r), by the binomial sum identity. In any parity class whose bits are nondecreasing chronologically, the selected ages among 0,…,i are all ages of that parity up to some R. With the convention that out-of-range binomials are zero, the total contribution from that class is

    even ages: binom(i−1,R+1);
    odd ages:  binom(i−1,R+1)−1.

An empty class contributes zero. These equalities follow by telescoping the alternating partial binomial sums. If the first bit belongs to a monotone parity class, the free unit of slack covers the sole possible negative contribution. If w_1=1 and w_3=0, separate the first bit as an isolated pulse. It contributes −1 only at the largest address i=k−1, and nowhere else. In that case all other activations start at j≥3, because an upper step at j=2 would give the forbidden initial 110. At the largest address, each nonempty active class then has R+1=k−j+1≤i−1, so its binomial is at least 1 and neither contribution is negative. The isolated pulse is covered too. The i=0 slack is 1−w_k, and lengths one and two are immediate. This proves the criterion at every stage without controlling deeper comparisons individually.

For n≥3 with w_1=1, if w_3=1 the odd class is already on, leaving floor(n/2)+1 even activation choices, counting never. If w_3=0, the even class cannot start at 2, leaving floor(n/2) choices; the odd tail can start at any odd site ≥5 or never, giving ceil(n/2)−1 choices. The sum is 1+floor(n/2)ceil(n/2); the same count holds for n=1,2.

## Arithmetic endpoints

The k-th gap is 2x_(k−1)(k), so one more Pascal sum gives the exact endpoint

    p(k)=3+2 Σ_(j=1)^k binom(k,j) w_j.

Thus first upper followed only by lower gives p(k)=3+2k; alternating upper/lower gives p(k)=3+2^k for k≥1; all upper gives p(k)=1+2^(k+1). For an all-prime trail the only successive strict prime choices are 5 over a repeat of 3, 7 over 9, 11 over 9, and 19 over 21. From 19 its candidates are 33 and 35. This is a finite obstruction to using the top-two choices as a prime closure strategy, not evidence that the actual primes ever violate Gilbreath.

The [curried Pascal atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) supplies the ordered boundary-to-Pascal map. Here two signed age classes are indispensable: retaining only the number of upper choices loses where the first certificate failure can happen. The primes do not follow these two controls beyond 11, so transfer to the actual prime-2 wall would require analyzing endpoints farther inside the reset interval.

## Replay

The replay compares the local language with literal prefix sums, checks each endpoint against the binomial formula, and checks the separate prime trail. The theorem above is not limited to the replay length.

```js
function literal(w){
 let x=[],p=3,ok=true,P=[2,3];
 for(const bit of w){let a=+bit,y=[a];
   for(const b of x){a+=b;y.push(a)}
   p+=2*a;P.push(p);x=y;let s=1;
   for(const b of x){if(b>s)ok=false;s+=b}
 }
 return {ok,P};
}
function closed(w){if(w.startsWith("110"))return false;
 for(let j=1;j+2<w.length;j++)if(w[j]==="1"&&w[j+2]==="0")return false;
 return true;
}
function choose(n,r){let z=1;for(let j=1;j<=r;j++)z=z*(n-j+1)/j;return z}
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const rows=[];
for(let n=1;n<=14;n++){let total=0;for(let a=0;a<2**n;a++){
 let w=a.toString(2).padStart(n,"0"),r=literal(w);
 if(r.ok!==closed(w))throw Error("forbidden word "+w);
 for(let k=1;k<=n;k++){let s=3;for(let j=1;j<=k;j++)s+=2*(+w[j-1])*choose(k,j);if(r.P[k+1]!==s)throw Error("endpoint "+w);}
 if(w[0]==="1"&&r.ok)total++;
 }if(total!==1+Math.floor(n*n/4))throw Error("count "+n);
 rows.push(total);
}
let alive=[""];
for(let k=1;k<=5;k++){
 alive=alive.flatMap(w=>[w+"1",w+"0"]).filter(w=>{const P=literal(w).P;return P.at(-1)>P.at(-2)&&prime(P.at(-1))});
 const expected=["1","10","101","1010",undefined][k-1];if(alive.length!==(expected?1:0)||alive[0]!==expected)throw Error("prime rail "+k);
}
if(literal("10101").P.at(-1)!==35||literal("10100").P.at(-1)!==33)throw Error("rail endpoints"); console.log(rows);
```
