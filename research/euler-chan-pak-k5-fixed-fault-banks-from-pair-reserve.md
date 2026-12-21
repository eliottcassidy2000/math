# K5 reserve gives fixed banks for mixed faults

The [complete K5 strong-border bank](https://github.com/eliottcassidy2000/math/blob/a1d380850e91641a9e30dd67b332608d9dc1869e/research/shannon-chan-pak-k5-full-bank-pair-reserve.md) has N=23,576 distinct nonconstant response classes; each pair of labeled cores is separated by at least S=9,888 classes. Pick one physical mask per class. A single fixed bank of q masks works for *all* 1,024 cores and every pattern of e silently wrong bits and s announced erasures as soon as it has minimum Hamming distance d=2e+s+1. Indeed after the s missing coordinates the distance is still ≥2e+1, and the e-error balls at different cores are disjoint.

Choose q distinct masks uniformly. For each core pair, the number of sampled separating masks stochastically dominates Hypergeom(N,S,q) by coupling (add separating classes). A union bound over 523,776 pairs shows a valid bank exists if

    523776 * sum_{j<d} binom(9888,j) binom(13688,q−j) < binom(23576,q).

The first q values satisfying this particular sufficient condition are:
- d=1: q=25.
- d=2: q=30.
- d=3: q=35.
- d=4: q=40.
- d=5: q=44.
- d=6: q=48.
- d=7: q=52.
- d=8: q=56.
- d=9: q=60.
- d=10: q=64.
- d=11: q=67.

In particular **35 fixed reads** suffice for one silent lie, **44** for two, or **48** for two lies plus one erasure. This is an existence bound without rereads, not an optimal fixed budget or a comparison with the separately verified smaller adaptive budgets. It can be turned into a deterministic selection algorithm by the method of conditional expectations: keep exact per-pair residual separating counts and select a remaining mask for which the expected count of insufficiently separated pairs does not increase. Averaging over the next choice guarantees one. The terminal expectation is an integer below one, hence zero.

```js
function choose(n,k){
 if(k<0||k>n)return 0n;
 let z=1n;for(let i=1;i<=k;i++)z=z*BigInt(n-i+1)/BigInt(i);
 return z;
}
const out=[];
for(let d=1;d<=11;d++)for(let q=d;q<=100;q++){
 let bad=0n;
 for(let j=0;j<d;j++)bad+=choose(9888,j)*choose(13688,q-j);
 if(523776n*bad<choose(23576,q)){out.push(q);break;}
}
if(out.join()!=="25,30,35,40,44,48,52,56,60,64,67")throw Error(out);
```

The lower fault budgets in the adaptive tree exploit changing the next mask after observing an answer. This theorem holds with a predetermined panel and counts only ordinary Hamming errors, not linear rank error.
