# The nonzero mod-three run language has an exact sign-flip enumerator

This refines the [three-lane inverse and Fibonacci language count](https://github.com/eliottcassidy2000/math/blob/1bc8c035d79ba228647a82e07a1e7b657b23d039/research/gilbreath_mod3_depth_two_three_lane_inverse_sign_language.md). Fix the nonzero first-fold residue κ and length m≥1 of the corresponding sign word. Let F_m(u) count **distinct feasible sign words**, with u for each sign change, not each occurrence on actual primes.

Identify complementary three-bit source states, taking A=001, B=010, C=011 as representatives. The update appends a bit without a constant triple; a sign change of the observed triple counts occurs iff the appended bit differs from the bit that leaves. The exact weighted transition matrix in these states is

    M(u) = [(0,1,u), (0,u,1), (1,0,0)].

Indeed A can move to B without a change or C with one; B moves to C without a change or B with one; C only moves to A without a change. Either initial orientation occurs, giving weighted total 2·1ᵀM(u)^(m−1)1 for binary sources.

Let t_j be the number of the m−1 changes positions belonging to lane j mod 3. Then

    F_m(u)=2·1ᵀM(u)^(m−1)1 + 2 − 2Σ_(j=0)^2 (1+u)^(t_j).

To remove source multiplicity, the two constant sign words each have three preimages, hence subtract four. By the three-lane inverse, the remaining nonunique words are exactly those changing on a single lane, with two preimages. On lane j any nonempty subset of positions can be marked, and there are two initial signs. Subtract 2[(1+u)^(t_j)−1] for each lane. This gives the formula, including at u=1.

## Uniform-language limiting flip density

For u near 1, the simple largest root λ(u) satisfies

    λ³ − uλ² − uλ + u² − 1 = 0.

Here λ(1)=φ=(1+√5)/2. The subtraction terms have exponential base 2^(1/3) at u=1, strictly smaller than φ, and remain smaller on an open neighborhood of 1. The primitive transition matrix therefore gives logarithmic moment growth (m−1)log λ(u)+O(1). Differentiating at u=1, λ'(1)=(2φ−1)/(φ+2)=1/φ. Thus a **uniformly selected feasible sign word** has limiting flip density 1/φ²≈0.381966, not 1/2. In fact the variance per position tends to λ''(1)/φ+φ^(-2)−φ^(-4), with λ''(1)=(10−6φ)/(φ+2). This is a uniform-language baseline only. An arithmetic law would need actual counts, including the unequal prevalence of different raw residue words and their signed gap comparisons; the longest observed prime run by itself cannot establish the density.

The replay enumerates binary sources through sign length 18, deduplicating by the named triple count word before counting changes. It verifies the full polynomial rather than just its value at u=1.

```js
console.log((()=>{
const add=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0)+(b[i]??0));
const u=a=>[0,...a],sum=a=>a.reduce(add,[]),p2=[1];
function check(m){
 let states=[[1],[1],[1]];
 for(let j=1;j<m;j++){const [a,b,c]=states;states=[c,add(a,u(b)),add(u(a),b)];}
 let F=sum(states).map(x=>2*x);
 F[0]+=2;
 for(let j=0;j<3;j++){const t=Math.floor((m+1-j)/3);let P=[1];for(let i=0;i<t;i++)P=add(P,u(P));P.forEach((v,i)=>F[i]=(F[i]??0)-2*v);}
 const S=new Set;
 function gen(a){if(a.length===m+2){S.add(a.slice(0,m).map((x,j)=>x+a[j+1]+a[j+2]).join(''));return;}
 for(let b=0;b<2;b++)if(a.at(-1)!==b||a.at(-2)!==b)gen([...a,b]);}
 gen([]);
 const G=Array(m).fill(0);for(const s of S){let k=0;for(let j=1;j<m;j++)if(s[j]!==s[j-1])k++;G[k]++;}
 if(G.join()!==Array.from({length:m},(_,i)=>F[i]??0).join())throw Error([m,F,G]);
 return G;
}
return Array.from({length:18},(_,i)=>check(i+1));
})());
```
