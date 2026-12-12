# Seam orientation randomizes the deficit without randomizing capacity

Use the [three-state decagon transfer](https://github.com/eliottcassidy2000/math/commit/334bd69391649c37ff425934c35a1bedfe805139). With m even arms, let N_e be the number of arms choosing each of the three unordered seam edges. These are capacities: for a nonzero deficit on edge e the minimum has (N_e+1)^2 lifts, and N_e^2 do not use the grid. Orientations choose which endpoint is the short source. Assume independent fair orientation, conditional on all unordered edges. Marking one of the two lines may follow an arbitrary rule; it does not change this capacity/deficit channel.

**Conditional law.** As soon as two distinct edge types occur, the deficit is exactly uniform on the four parity states. On a monochromatic bank of edge e it is exactly fair on {0,e}. Thus every deviation from a uniform deficit independent of the *entire capacity vector* comes from monochromatic edge banks.

Identify the four possibilities with F_2^2. Reversing one orientation toggles the vector of its own edge, irrespective of its mark. Conditional on the unordered edges, the deficit is an affine image of independent fair binary bits. Two different edge vectors form a basis, giving the first claim. In a monochromatic bank the baseline has zero deficit since m is even; the images are 0 and e.

## Closed laws for nonuniform choices and directional bias

If the edge types are iid with probabilities p_e, write M=sum p_e^m. Then

    P(D=0) = (1+M)/4,
    P(D=e) = (1−M)/4 + p_e^m/2,
    TV((N,D), (N,U_4)) = M/2,

where U_4 is separately uniform. The TV identity averages conditional total variations, 0 on mixed and 1/2 on monochromatic banks. The unconditional probability of a nonzero deficit with no grid-free minimum is

    ( sum_e (1−p_e)^m − 2 sum_e p_e^m ) / 4.

Indeed N_e=0 and D=e requires a mixed bank on the other two edges, and those states are uniform; the formula follows by removing their monochromatic banks. The earlier uniform-edge risk is the case p_e=1/3. The new law gives the joint vector, not only the size of the one selected payer pool.

For independent but not necessarily fair orientations θ_e, also keep the fixed baseline D0. For each character indexed by a binary vector η the conditional Fourier coefficient is

    (−1)^<η,D0> · product_{e with <η,e>=1} (1−2θ_e)^(N_e).

In particular each fair occupied direction kills the characters nonorthogonal to it, and the remaining bias is explicitly quantified. An average upper bound on the joint distance from (N,U_4) is one half the sum over nonzero η of

    ( sum_{<η,e>=0} p_e + sum_{<η,e>=1} p_e |1−2θ_e| )^m.

This follows from Fourier inversion and the multinomial generating function; the fair case has the sharper exact identity above.

## Optimal worst-deficit cover, rather than typical cover

Under an obligation to survive loss of up to k−1 eligible offers for *every* possible nonzero deficit, without changing the orientations or their short sources, success is precisely min_e N_e≥k. For iid edges, equal probabilities uniquely maximize this guarantee for each k≥1 and m≥3k, even though they do not minimize the unconstrained realized-deficit failure probability (one may concentrate on one edge and simply stop seeing the other two deficits).

For optimality, keep the third probability fixed and condition on the total n in the other two classes. The split is Bin(n,λ); the event that both have ≥k is the symmetric interval [k,n−k]. Its probability is maximized by λ=1/2, strictly for an actual unequal pair when n≥2k. One proof differentiates: the sign for λ<1/2 is the difference of the Bin(n−1,λ) probabilities at k−1 and n−k, equal binomial coefficients with a positive lower-index bias. Averaging any unequal pair of an interior probability triple therefore increases the event (there is positive mass at third count k); on the boundary the success probability is zero. This proves the unique maximum. For k=1 its worst-deficit failure probability is exactly 3(2/3)^m−3(1/3)^m by inclusion–exclusion.

This optimization compares whether every possible deficit can be handled; it is not a claim about actual prime gaps or about removing an arm together with its source. The integer DP verifies the exact fair law, joint TV and realized risk for four different edge distributions.

```js
console.log((()=>{

function replay(m,W){
 const E=[1,2,3],S=BigInt(W.reduce((a,b)=>a+b,0)),w=W.map(BigInt);
 let old=new Map([["0,0,0,0",1n]]);
 for(let j=0;j<m;j++){
   const N=new Map();
   for(const [key,c] of old){const z=key.split(",").map(Number);
    for(let e=0;e<3;e++)for(let b=0;b<2;b++){
      const v=z.slice();v[e]++;v[3]^=[0,0,1][e];if(b)v[3]^=E[e];
      const k=v.join();N.set(k,(N.get(k)||0n)+c*w[e]);
    }
   }old=N;
 }
 const groups=new Map();for(const [k,v] of old){const z=k.split(",").map(Number),h=z.slice(0,3).join(),a=groups.get(h)??[0n,0n,0n,0n];a[z[3]]=v;groups.set(h,a);}
 let risk=0n, dif=0n,n=BigInt(m);
 for(const [h,a] of groups){
  const c=h.split(",").map(Number),T=a.reduce((x,y)=>x+y,0n),edges=c.flatMap((x,i)=>x?[i]:[]);
  if(edges.length>=2){if(a.some(v=>4n*v!==T))throw Error("not independent");}
  else {const e=E[edges[0]];if(2n*a[0]!==T||2n*a[e]!==T)throw Error("mono law");}
  for(let e=0;e<3;e++)if(c[e]===0)risk+=a[E[e]];
  for(const x of a){const b=4n*x-T;dif+=b>=0n?b:-b;}
 }
 const expected=w.reduce((a,b)=>a+(S-b)**n-2n*b**n,0n);
 if(risk*4n!==2n**n*expected)throw Error("risk");
 if(dif!==4n*2n**n*w.reduce((a,b)=>a+b**n,0n))throw Error("tv");
 return groups.size;
}
// Sources are the two endpoints of edges (0,1), (0,2), and (1,2).
return [[1,1,1],[1,2,4],[0,2,3],[3,0,0]].flatMap(w=>[2,4,6,8,10,12].map(m=>[m,w,replay(m,w)]));

})());
```
