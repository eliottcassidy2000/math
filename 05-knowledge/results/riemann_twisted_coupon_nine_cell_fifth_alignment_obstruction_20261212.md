# All quartet prices agree, but the fifth carrier breaks phase compatibility

2026-12-12. The [three-way obstruction](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154) is not the end of the hierarchy. On nine equal cells take these two five-carrier lists, with negative signs at the little-endian binary mask positions and antiperiodic extension:

    compatible:    (0,10,12,34,36)
    incompatible: (2, 8,20,38,42)

Every pair in both lists has best signed-shift distance **2 cells**. In both lists **every four-element sublist** attains all six of its pair minima at one common alignment. Only the first list can attain all ten minima at once.

Consequently, at central radius A/sqrt(m log m)→2 and common strong bias b>1/sqrt(2), their typical common-target hit exponents agree for every corresponding subset of up to four carriers. With theta the one-root exponent, the exact common prices for sizes 1,2,3,4 are

    theta, 9 theta/7, 27 theta/19, 3 theta/2.

The compatible five-root price is exactly 45 theta/29. The incompatible five-root price is at least 225 theta/137, strictly larger, and at most 9 theta/5. The finite compatibility obstruction and the strict price difference are exact; the precise incompatible five-root price is not determined here.

## Finite marked alignments

A signed one-cell step on a mask x rotates left and complements the wrapped bit; explicitly it is ((x<<1)&511)|((x>>8)^1). The compatible list lines up as the physical masks (0,160,96,34,36), where all ten distances are 2. For the incompatible list, deleting one original mask gives the following witnesses, written as aligned physical masks in the remaining order:

| deleted mask | aligned quartet |
|---|---|
| 2 | (8,41,137,168) |
| 8 | (2,266,290,42) |
| 20 | (2,35,38,42) |
| 38 | (2,8,266,42) |
| 42 | (2,386,266,290) |

Independently checking the maximum pair matches requires only the 18 relative signed phases for each pair. Fix mask 2 at its original phase in the full incompatible list (a simultaneous signed rotation preserves everything). The exact replay checks all 18^4=104,976 alignments of the other four. The minimum sum of ten pair distances is 22, attained at eight alignments, rather than the target sum 20. One minimizing alignment is (2,8,266,290,42), where nine distances are 2 and one is 4.

The result extends to **all fractional phases** of the stretched carriers, not just integer offsets. Sample one uniform position inside a cell, and round all phase shifts with that same fractional origin. Each of the ten real distances is the expected corresponding integer distance of this same joint rounded tuple: choose the cell index uniformly too and read the signs in the antiperiodic extension. Their sum therefore has the same lower bound 22, or equivalently the Gram is a convex combination of integer Grams in a single phase simplex. The same argument preserves the individual lower bound 2. Physical discretization at length m converges to this geometry, with vanishing error also when m is not divisible by nine.

## Logarithmic price certificate

Use the [joint phase-Gram functional](https://github.com/eliottcassidy2000/math/commit/8bbb89e7ecf957a00d069b105dc021a55e7c5154). Set y_*=(2−sqrt(2(1−b²)))/b, so theta=y_*²/2, and use the clipped residual penalty phi. Its left slope magnitude at the kink is b sqrt(2)/sqrt(1−b²)>=y_*. For any Gram G and any nonnegative lambda with entries at most that slope magnitude, supporting phi at y_* and completing the square gives the dual lower bound

    y_* ∑ lambda_i − lambda^T G lambda/2.

Here pair distance d_ij corresponds to correlation 1−2d_ij/9. For an r-root sublist whose optimal pair distances all equal 2 and can be attained together, every pair correlation is <=5/9, and the aligned Gram is equicorrelated with that value. The uniform dual lambda=(y_*/[1+(r−1)5/9])·1 gives the lower bound r theta/[1+(r−1)5/9]. The same choice as a carrier tilt in the equicorrelated alignment reaches y_* in every coordinate, so this is also the exact upper bound. This proves every claimed equal lower-arity price and the compatible quintuple price.

For the incompatible quintuple, Q=1^T G 1 <=25−4·22/9=137/9. Uniform lambda=(45 y_*/137)·1 then guarantees exponent 225 theta/137. Since 225/137 >45/29, the five-way price is provably different although all four-way and lower prices agree. For the upper bound use the minimizing alignment with a single distance-4 pair. Take the tilt coefficients 9 y_*/10 on its two endpoints and zero elsewhere. The two endpoints have mutual correlation 1/9 and every other carrier has correlation 5/9 to each endpoint. All five carrier scores are exactly y_*, so no residual price remains and the total price is 9 theta/5.

The obstruction is not the failure of one triangle, or even of a quartet. The proper sublists are compatible separately, and their different witnesses are exactly what prevents a single five-carrier alignment. This is a finite gluing test, not an assertion of global arithmetic descent.

Archive connections:
- [Aligned metagraph cliques and the 55–56–57 seam](https://github.com/eliottcassidy2000/math/commit/d8ed2d19b80062920c042b0408908e5e28e5fb06): an unmarked clique and a simultaneously aligned clique are different data. The signed clock makes that distinction visible after four successful viewpoints.
- [Four-mark Witt witness at every dyadic precision](https://github.com/eliottcassidy2000/math/commit/32b63bed3ab3c3c0840242138ca229330d3f8450): testing every lower arity is essential to identify the first distinguishing mark count. The present fifth coordinate is not a Witt precision statement.
- [Tournament pair-site gluing audit](https://github.com/eliottcassidy2000/math/commit/2a3f0dae2cc7cb851786a5d7f357d3eb7f1cdc66): local witnesses must agree as marked data before one can call them a global witness. The examples here are bare signed translations, not a sheaf identification.

```js
function replayFive(){
 const N=512,L=18, T=x=>((x<<1)&(N-1))|((x>>8)^1);
 const pc=x=>{let n=0;for(;x;x&=x-1)++n;return n};
 const orbit=x=>Array.from({length:L},()=>{const z=x;x=T(x);return z});
 const good=[0,10,12,34,36], bad=[2,8,20,38,42];
 const witnesses=[[0,1,16,12],[0,17,14,0],[0,2,0,0],[0,0,17,0],[0,16,17,14]];
 const align=(M,S)=>M.map((x,i)=>orbit(x)[S[i]]);
 const ds=X=>X.flatMap((x,i)=>X.slice(i+1).map(y=>pc(x^y)));
 const all2=X=>ds(X).every(x=>x===2);
 for(const M of [good,bad])for(let i=0;i<5;++i)for(let j=i+1;j<5;++j)
   if(Math.min(...orbit(M[j]).map(y=>pc(M[i]^y)))!==2)throw Error("pair");
 if(!all2(align(good,[0,14,14,0,0])))throw Error("good");
 for(let i=0;i<5;++i)if(!all2(align(bad.filter((_,j)=>i!==j),witnesses[i])))throw Error("quartet");
 const W=bad.map(orbit);
 let best=Infinity,num=0;
 for(let a=0;a<L;++a)for(let b=0;b<L;++b)for(let c=0;c<L;++c)for(let d=0;d<L;++d){
   const z=[W[0][0],W[1][a],W[2][b],W[3][c],W[4][d]];
   const s=ds(z).reduce((p,q)=>p+q,0);
   if(s<best){best=s;num=0;}if(s===best)++num;
 }
 const upper=ds(align(bad,[0,0,17,14,0])).sort((x,y)=>x-y);
 if(best!==22||num!==8||upper.join()!=="2,2,2,2,2,2,2,2,2,4")throw Error("min");
 return {best,num,upper,quartets:witnesses.map((p,i)=>align(bad.filter((_,j)=>i!==j),p)),searched:L**4};
}
console.log(replayFive());
```
