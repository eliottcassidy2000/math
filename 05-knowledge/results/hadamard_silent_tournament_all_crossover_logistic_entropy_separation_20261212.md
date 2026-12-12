# The logarithmic shift and logistic law at every silent-edit crossover

Combine [the all-density motif selection](https://github.com/eliottcassidy2000/math/commit/50310724652648ab118e8155f0b28ee6b200aafa) with [Gauss's first crossover laws](https://github.com/eliottcassidy2000/math/commit/ebca64a0e32ed2ea5c7b456af6f408bd23151101). At **every** neighboring-support crossing, the actual crossover is logarithmically earlier than the equal-rate point. The correct fixed-width mixture is logistic on the parity lattice. The proof of negligible overlap now needs no enumeration of the possible intersections of carrier supports.

Let L_- and L_+ be the two canonical profiles with s_-<s_+, and alpha their equal-rate density. Write P_L for the outside generating polynomial, z_L=exp(t_L) for its unique saddle at that density, and V_L for the tilted variance. Then t_->0>t_+, and let delta=t_-−t_+.

Use H_L for the exact internal edit-count generating polynomial of one such permutation, and Z_L for its permutation centralizer factor on the moved vertices, multiplied by two if the canonical profile has a long cycle. The extra two identifies the two inverse certificate permutations on that same carrier. Put
```
C_L = 2 H_L(z_L) / [ Z_L sqrt(2π V_L) P_L(z_L)^s_L ].
center = alpha n - [(s_+−s_-) log n + log(C_+/C_-)]/delta.
```
At allowed integer k within bounded distance of center, conditioned on silence the probability of the upper carrier is
```
1 / [1+exp(−delta (k−center))] + o(1).
```
The law also gives asymptotic odds on a wider O(log n) window about alpha n. With probability 1−o(1) there is just one carrier. A profile made entirely of transpositions supplies one mask. A profile with an extra cycle of length 3, 4 or 5 supplies two masks with probability 1−o(1).

The internal polynomial is literal: an orbit with unordered-pair length j and orientation twist e gives the factor ((1+z)^j+(−1)^e(1−z)^j)/2^j. Multiply over the internal orbits. Thus the constants can be found on s_L vertices, not by enumerating huge labeled tournaments.

## Saddle mass and multiplicity

Take the exponential tilt at t_L on n−s_L outside rows and on the O(1) internal comparisons. This sums to a lattice of span two, including the internal twist that fixes its parity. For k=alpha n+O(log n) the target differs from the tilted mean by O(log n), so the local limit gives the factor 2/sqrt(2π n V_L). Untilting and multiplying by the exact carrier multiplicity (n)_(s_L)/Z_L gives expected carrier count
```
C_L n^(s_L−1/2) exp[−n I_L(alpha)−t_L(k−alpha n)] (1+o(1)).
```
On a long cycle a positive proportion of outside orbits under the tilt have two changes, a proper subset since the length is at least 3; the two inverse permutations therefore give different masks except on an exponentially small subevent. For an all-transposition profile the permutation is an involution and gives one mask.

## One entropy argument separates all distinct carriers

Embed the supports of two proposed permutations in their union. Let W_1,W_2 be the two changed-incidence counts for one fixed outsider, evaluated on the same vector of independent fair bits. Their tilted row laws are nu_i proportional to exp(t_i W_i) times the original uniform law. These laws are unique entropy minimizers among row laws having mean alpha for W_i: subtract the nonnegative relative entropy to nu_i from the variational objective, with equality only at nu_i.

At a crossing the two entropies equal the common rate. The same holds for two carriers of the same profile. If nu_1 already gave mean alpha for W_2, uniqueness would force nu_1=nu_2. This is impossible for distinct carriers. Equality would give t_1 W_1=t_2 W_2 as functions, since the all-equal incidence vector has both counts zero. With opposite saddle signs the functions are nonnegative and nonzero, so cannot agree. With the same profile the saddles are equal, and equality of W_1 and W_2 would mean identical undirected cycle-edge multisets (read the quadratic coefficient of each pair of bits). This is precisely the same carrier up to reversing the one long cycle.

It follows that under the first tilt the second exact count requires a fixed nonzero deviation in the row mean. Since only O(1) comparisons are internal to the union, Chernoff gives exponentially small probability for that count. The first exact count costs only the polynomial local-limit factor. Thus the joint event is exponentially smaller than the leading mass, uniformly over the finitely many overlap patterns at these fixed supports. Summing over polynomially many labelings justifies replacing occurrence probabilities by expected carrier counts. Nonleading types have the strict rate gap proved by the motif law. The ratio of the two surviving expectations gives the claimed center and mixture.

## Computable next examples

Natural logarithms; each center is alpha n minus the displayed log n coefficient and constant. The replay also reproduces both previously reported first crossings.

| Cycles below → above | alpha | log n coefficient | constant |
|---|---:|---:|---:|
| (4) → (3,2) | 2.2142776201 | 2.6914592055 | 3.9319469459 |
| (2,2) → (5) | 2.2791028908 | 3.1493458478 | 5.9669662437 |
| (3,2) → (2,2,2) | 2.7153830091 | 4.5019257569 | 0.2591998698 |
| (5) → (4,2) | 2.7207121385 | 3.1543355076 | 6.2782934263 |

```js
function report(L,U){
const P=(a,z)=>((1+z)/2)**a+((1-z)/2)**a;
const s=L=>L.reduce((u,x)=>u+x,0);
function setup(L){let p=[],o=0,s0=s(L);for(const a of L){for(let i=0;i<a;i++)p.push(o+(i+1)%a);o+=a;}
 const E=[],J=Array.from({length:s0},()=>[]);for(let i=0;i<s0;i++)for(let j=i+1;j<s0;j++)J[i][j]=J[j][i]=E.push([i,j])-1;
 const C=[], seen=new Set();for(let k=0;k<E.length;k++)if(!seen.has(k)){
  let l=0,e=0,t=k;do{seen.add(t);const [i,j]=E[t];l++;e^=+(p[i]>p[j]);t=J[p[i]][p[j]];}while(t!==k);
  C.push([l,e]);}
 const v=L.reduce((z,x)=>z*x,1),h=L.filter(x=>x===2).length;
 return {C,Z:v*Array.from({length:h},(_,i)=>i+1).reduce((z,x)=>z*x,1)*(L.some(x=>x>=3)?2:1)};
}
function rate(a,L){
 const disc=z=>L.reduce((z0,l)=>z0*Math.pow(1/2,l)*((1+z)**l+(1-z)**l),1);
 function m(z){return L.reduce((y,l)=>y+z*l*((1+z)**(l-1)-(1-z)**(l-1))/((1+z)**l+(1-z)**l),0);}
 let lo=.00001,hi=1e5;for(let i=0;i<100;i++){const z=Math.sqrt(lo*hi);if(m(z)<a)lo=z;else hi=z;}
 const z=Math.sqrt(lo*hi),A=setup(L),H=A.C.reduce((u,[l,e])=>u*((1+z)**l+(e?-1:1)*(1-z)**l)/2**l,1);
 const e=.000001,V=(m(z*Math.exp(e))-m(z*Math.exp(-e)))/(2*e);
 return {rate:a*Math.log(z)-Math.log(disc(z)),t:Math.log(z),c:2*H/(Math.sqrt(2*Math.PI*V)*A.Z*disc(z)**s(L))};
}
let lo=s(L)/2,hi=s(U)/2;for(let i=0;i<70;i++){const a=(lo+hi)/2;if(rate(a,L).rate>rate(a,U).rate)hi=a;else lo=a;}
const a=(lo+hi)/2,l=rate(a,L),u=rate(a,U),t=l.t-u.t;
return {L,U,a,t,log_n:(s(U)-s(L))/t,constant:Math.log(u.c/l.c)/t};
}
for(const [L,U] of [[[2],[4]],[[3],[2,2]],[[4],[3,2]],[[2,2],[5]],[[3,2],[2,2,2]],[[5],[4,2]]])console.log(report(L,U));
```
