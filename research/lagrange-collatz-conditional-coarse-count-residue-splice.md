# Conditional independence of count residues given coarse Collatz comparison counts

Combine the [weighted primitive Fourier residue law](https://github.com/eliottcassidy2000/each-problem/commit/4fe419d759d1ec1f2c1636f58a1e44e576f070f9) with the [rectangle comparison](https://github.com/eliottcassidy2000/math/commit/86c04e00aec4918fe87be8b6a15a2fc6384a09d7). For independent uniform l-bit X,Y and Z=X+Y mod 2^l, let J=(J_l(X),J_l(Y),J_l(Z)) be the shortcut odd-step counts. Let C_W be the vector of coarse bins of J−l/2 on a grid of integer width W, with arbitrary fixed offsets for the three coordinates. Let V_M=J mod M coordinatewise.

For 1≤r≤l/2 and W≥1,

    TV(Law(C_W,V_M), Law(C_W) × Uniform((Z/M)^3))
      ≤ C [ (1+sqrt(r))(1/W+1/sqrt(l))
              + M^(3/2)(r^(-1/4)+exp(−c r/M²)) ].

The left side is exactly the average conditional TV of the residues given the coarse counts, not a uniform claim for vanishing-probability bins. In particular, for any W→∞ with W≤sqrt(l), choosing r about M² W^(4/3) gives o(1) whenever M=o(W^(1/3)). At Brownian scale W comparable to sqrt(l), the growing M=o(l^(1/6)) residue law therefore survives conditioning on the coarse count register.

## 1. The suffix residue law holds after any revealed lower prefix

Reveal the low l−r bits of X and Y. The r unread bits U,V are still independent uniform. On these two prefix classes the shortcut dynamics up to the cut has three affine forms

    A U+a, B V+b, C(U+V)+c  (mod 2^r),

where A,B,C are odd and may depend on the entire exposed prefix; c includes the addition carry. This is an exact fixed-parity-prefix identity, not a restart of independent orbits.

The cited weighted Fourier proof is uniform under these affine changes. At frequency k the three Fourier coefficients occur at fixed odd multiples of k (the invertible multipliers), with a unit phase from the translations. Odd multiples permute each primitive frequency set and preserve its exact Parseval mass and sup bound. Hölder's weighted three-factor bound therefore still applies. Even frequencies reduce the affine model at one fewer bit with the same integer parameters reduced modulo the smaller power, multiplying by the same independent one-step binomial factor. Iterating gives the same uniform characteristic-function error O(r^(-1/4)). Fourier inversion on (Z/M)^3 yields the cited TV bound uniformly on *every* exposed prefix. Adding the fixed prefix counts only translates uniform residues.

## 2. Coupling the coarse count to the prefix count

Center the prefix counts at (l−r)/2 and place them on the same grid; call the result C'_W. It is prefix-measurable, so step 1 proves the product-uniform bound for (C'_W,V_M). A coordinate shifts between the two grids by the centered suffix count. Its conditional marginal law is centered Bin(r,1/2) for every prefix, because the corresponding affine form is an odd-slope uniform word. Thus this scalar shift is independent of that coordinate's prefix count and has expected absolute value at most sqrt(r)/2.

For any unimodal integer law with largest atom p*, its periodization modulo integer W has largest atom at most 1/W+2p*. Indeed, the sum of cyclic absolute adjacent differences of the periodized masses is at most the unperiodized variation 2p*. A deterministic shift of magnitude d changes the bin only if the prefix count lies in at most O(1+d) residue classes mod W. The prefix marginal is Bin(l−r,1/2), so p*=O(l^(-1/2)). Average over the scalar shift, then union bound over the three coordinates. This gives the first term of the displayed estimate for Pr(C_W≠C'_W); switching both the joint law and its coarse marginal costs at most twice that probability.

## 3. A two-scale product law, compared with independent coarse binomials

For any W≫l^(1/3)(log l)^(5/6), the coarse register C_W itself is within o(1) TV of the same bins applied to three independent Bin(l,1/2) counts. Restrict to a cube of radius O(sqrt(l log l)) around the means; the omitted mass is o(1) by the exact marginal binomial tails. The cube has O((1+sqrt(l log l)/W)^3) grid boxes. The rectangle comparison supplies O(log l/sqrt(l)) error for each box; their sum tends to zero. Thus under both window conditions the *entire* coarse-plus-residue register is close in TV to independent coarse binomials times uniform residues. It does not read the middle digits between the residue and the coarse bin, so it is not full count TV and has no positive-orbit convergence consequence.

Replay: 36 exact finite splices for lengths 4–9, widths 2,3,5 and moduli 2,3. This checks the coupling bookkeeping, not spectral concentration.

```js
(() => {
function J(x,l){let a=0;while(l--){a+=x&1;x=(x&1)?(3*x+1)/2:x/2;}return a;}
let out=[];
for(let l=4;l<=9;l++)for(const w of [2,3,5])for(const M of [2,3]){
 const N=1<<l,t=l-Math.floor(l/2),Q=M**3,H=Array.from({length:N},(_,x)=>J(x,l)),P=H.map((_,x)=>J(x,t));
 const C=H.map(h=>Math.floor((h-l/2)/w)),D=P.map(h=>Math.floor((h-t/2)/w));
 const F=new Map(),G=new Map();let d=0;
 function add(T,k,r){let A=T.get(k);if(!A){A=Array(Q+1).fill(0);T.set(k,A);}A[r]++;A[Q]++;}
 for(let x=0;x<N;x++)for(let y=0;y<N;y++){
 const z=(x+y)%N,k=[C[x],C[y],C[z]].join(),m=[D[x],D[y],D[z]].join(),r=(H[x]%M)*M*M+(H[y]%M)*M+(H[z]%M);
 add(F,k,r);add(G,m,r);if(k!==m)d++;
 }
 const tv=T=>{let s=0;for(const A of T.values())for(let i=0;i<Q;i++)s+=Math.abs(Q*A[i]-A[Q]);return s;};
 const f=tv(F),g=tv(G);
 if(f>g+4*Q*d||g>f+4*Q*d)throw Error("splice TV");
 out.push([l,w,M,f,g,4*Q*d]);
}
return out.length;
})()
```
