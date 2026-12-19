# Exact totient deficits through the linear Rule 90 mass window

Let N_n(k) count level-n dyadic distance boxes of mass k/3^n in the Rule 90 half-strip limit. The [small-mass theorem](https://github.com/eliottcassidy2000/math/blob/7eb14df1e73ffa2e1a23749168054b91e9e0eea9/research/rule90-distance-exact-small-box-multiplicities.md) gives N_n(k)=φ(k) once n≥k−1. The first correction is uniform as k grows:

    1 ≤ k ≤ n+1:   N_n(k) = φ(k),
    n+2 ≤ k ≤ 2n:  N_n(k) = φ(k)−2,
    k = 2n+1:      N_n(k) = φ(k)−6   (n≥3).

Through mass 2n/3^n the only delayed addresses are (1,k−1) and (k−1,1). The first four additional omissions are the two orders of (2,2n−1) and (n,n+1).

## Proof

Use the positive coprime pair (a,b) of sum k just before the last 1-shear in the backward address. Its required dyadic depth is one plus the number of subtractive steps from (a,b) to (1,1). So the two unit-coordinate pairs take k−1 levels.

If both coordinates are at least 2, stop when the path first reaches (1,c) up to order, with c≥2, after L≥1 steps. The pair just before that was (c,c+1) up to order. Each of the first L−1 steps decreases the sum by at least two, hence k≥2c+1+2(L−1). The total depth is L+(c−1)+1=L+c≤floor((k+1)/2). This proves the first two lines.

For k=2n+1 a non-unit pair is missing exactly when the inequality is equality. If L=1 it is the nearly equal pair (n,n+1). If L>1 all the first L−1 steps preserve a coordinate 2. Hence the pair immediately before (1,c) is (2,3) up to order, and the original pair was (2,2n−1), up to order. Conversely both attain equality. Including the two unit-coordinate pairs makes six omissions for n≥3.

This is the low-mass counterpart of [the Fibonacci extremum](https://github.com/eliottcassidy2000/math/blob/c1bc2f24e8fa3e6e1f368f199aaa89b0cec396ea/research/rule90-distance-all-integer-collision-moments-and-fibonacci-max.md) and the [one-defect high-mass tier](https://github.com/eliottcassidy2000/math/blob/34d2102a3440780552afa19c6cc7fec889ad0380/research/gauss-rule90-stern-near-maximal-radial-cells-by-one-defect.md). Alternating shears maximize mass, while late low-mass addresses are controlled by how long subtraction preserves a unit or a 2.

## Exact replay through level 17

~~~js
console.log((function(){
let v=[[1,1]], checks=0;
function phi(k){let n=0;for(let j=1;j<=k;j++){let a=k,b=j;while(b){[a,b]=[b,a%b];}n+=a===1;}return n;}
for(let n=0;n<=17;n++){
 let H=Array(2*n+2).fill(0);for(const [a] of v)if(a<H.length)H[a]++;
 for(let k=1;k<=2*n;k++){let e=phi(k)-2*(k>=n+2);if(H[k]!==e)throw Error([n,k,H[k],e]);checks++;}
 if(n>=3&&H[2*n+1]!==phi(2*n+1)-6)throw Error([n,H[2*n+1]]);
 v=v.flatMap(([a,b])=>[[a,a+b],[a+b,b]]);
}
return checks;
})());
~~~
