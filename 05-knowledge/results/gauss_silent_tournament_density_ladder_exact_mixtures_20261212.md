# Exact silent-edit mixtures at every noncentral linear density

December 12, 2026. [Hadamard's four-motif law](https://github.com/eliottcassidy2000/math/commit/50310724652648ab118e8155f0b28ee6b200aafa) classifies the exponential rates. The [first two windows](gauss_silent_tournament_carrier_crossover_log_shift_20261212.md) and [Kaczynski's independent calculation](https://github.com/eliottcassidy2000/math/commit/d3f03ff76c65ac33ca808eff6b877fc4d513464a) tracked overlaps by hand. The point here is that **one likelihood-overlap inequality controls all supports**. With the internal pair orbits retained, it gives the full relative probability, the mask distribution, and the shifted crossover at every adjacent pair of means.

## Exact carrier masses

Use a uniform labeled n-vertex tournament. A candidate carrier is an unordered matching of t transpositions together with an unoriented m-cycle for m=3,4,5, or no residual cycle (m=0). Its support has size s=2t+m and its parity is t+1_(m=4) modulo 2. Count inverse orientations of that one cycle only once, since a permutation and its inverse always have the same flip count. For each type define
```
 P_l(z) = ((1+z)/2)^l + ((1−z)/2)^l
 Q(z) = P_2(z)^t · P_m(z)           (ignore P_m if m=0)
 H(z) = z^(t+1_(m=4)) P_2(z)^(t(t−1)) · J(z)
 J(z) = 1                                                   if m=0,
        P_lcm(2,m)(z)^(t gcd(2,m)) P_m(z)^floor((m−1)/2)    otherwise.
 N(n) = (n)_s / [2^t t! · (2m if m>0 else 1)].
 M(n,k) = N(n) [z^k] H(z) Q(z)^(n−s).
```
Here (n)_s is the falling factorial. The exterior rows give Q. The t two-element flipped pairs are compulsory. Between two transpositions there are two even pair orbits of length two. Between a transposition and the exceptional cycle there are gcd(2,m) even pair orbits of length lcm(2,m). Inside the exceptional cycle, circular distances give floor((m−1)/2) even orbits; the opposite pair orbit of a 4-cycle is odd of length two, hence one more compulsory flip. This proves H exactly. The label count N chooses the unordered matching and an unoriented cycle.

Fix a parity and a compact density strip not meeting a canonical mean. Take the one or two neighboring canonical types from Hadamard's rate classification; denote their masses by M_i. Then
```
  P(silence at k) = (sum M_i)(1+O(exp(−c n))).
```
Conditional on silence there is a single qualifying carrier except with exponentially small probability, and its type probabilities are M_i/(sum M_i)+O(exp(−c n)). Its mask count is one if m=0, two if m>0. This holds through every rate crossing. It does not address moderate deviations tending to a canonical mean; there the tilts can vanish and multiple supports can appear.

## One overlap proof for all motifs

Outside the union of two bounded supports there are independent fair binary rows b on the union. A candidate's exterior edit count is the sum f(b) of disagreement indicators for edges of its undirected graph: a transposition is one weight-two edge and the residual cycle uses weight-one edges. For a second candidate write g(b). Let a and b0 be their optimal scalar log tilts at the target density. They are both bounded away from zero on the selected compact strip. Put
```
  rho = E exp((a f + b0 g)/2) / sqrt(E exp(a f) · E exp(b0 g)).
```
Cauchy–Schwarz gives rho≤1, with equality only if a f−b0 g is constant. Write disagreement on an edge {i,j} as (1−x_i x_j)/2 in fair sign coordinates. The nonconstant Walsh characters x_i x_j are linearly independent, so equality would require proportional weighted edge lists. For these graphs the edge list uniquely tells which components are isolated doubled edges and which are simple cycles; proportional nonzero lists must therefore be identical and correspond to the same carrier. For distinct carriers rho<1 uniformly by compactness and the finite number of overlap types.

For two exact hits, the exterior sums must both be k+O(1), because only arcs meeting the omitted bounded set internally are missing. Apply the half-sum tilt: the two-event probability is at most O(1) rho^n exp(−n(I_1+I_2)/2), with I_i the exact marginal exponential rates at k/n. This is exponentially below the larger point mass, even when the two exponents tie. Count polynomially many carrier pairs and apply Bonferroni. All other types have a strict rate gap by the cited classification; the growing-support estimate there excludes large supports uniformly. Thus the sum of carrier masses is asymptotically exact with exponential relative error.

For m>0, the permutation and its inverse might be different maps that give the same mask. Equality requires their exterior rows on the exceptional cycle to be invariant under rotating by two. Some row patterns violate this, and all have positive probability bounded below at the bounded tilted parameter. No violation on n−s independent rows is exponentially unlikely under that tilt, relative to the exact-count event (which has only a polynomial saddle penalty). This gives the stated mask multiplicity also for m=5.

## Read the complete transition, not only its exponent

Let z solve z Q'(z)/Q(z)=alpha, V be the tilted exterior variance in edit units, and let
```
 I(alpha) = alpha log z − log Q(z),
 A(alpha) = [2 H(z) Q(z)^(−s)] / [2^t t! · (2m if m>0 else 1) · sqrt(2 pi V)].
```
Then M(n,k)=(A(alpha)+o(1)) n^(s−1/2) exp(−n I(alpha)). The factor 2 is the lattice spacing of the exterior edit count. The bounded internal shifts in H do not change the leading tilted Gaussian density but multiply it by H(z), so are necessary for the window constant. Between neighboring means write s_−,s_+ for the adjacent support sizes, alpha_* for the equal-rate point, and g=log(z_−/z_+)>0 there. In a bounded window around
```
 k = alpha_* n − (s_+−s_−) log(n)/g − log(A_+/A_−)/g
```
the probability of the larger carrier is logistic in g times the displacement from that center, with o(1) error on the appropriate parity lattice. In particular every support-level crossing is shifted by its exact difference of label powers.

For the next two transitions beyond those in the earlier note:
- Odd, 4-cycle versus transposition plus 3-cycle: center approximately 2.2142776201 n − 2.6914592055 log(n) − 3.9319469460.
- Even, double transposition versus 5-cycle: center approximately 2.2791028908 n − 3.1493458478 log(n) − 5.9669662435.

The sign-character argument is also a matrix dictionary: distinct undirected weighted comparison rows give distinct canonical tilts, and their Hellinger affinity (the displayed rho) measures how much explanatory overlap can remain. It does not assert an arithmetic Frobenius descent or a Chan–Pak closure theorem.

## Exact replay

268,560 literal tournament evaluations over 20 pairs (order, motif) at n=3,4,5,6 independently verify the internal orbit formula, including both five-site motifs and mixed pairs with a 4-cycle. All histogram comparisons are integers.

```js
function histogram(n,permutation){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const ix=new Map(E.map((e,i)=>[e.join(),i]));
 const a=E.map(([i,j])=>{
  const u=permutation[i],v=permutation[j];
  return [ix.get((u<v?[u,v]:[v,u]).join()), +(u>v)];
 });
 const h=Array(E.length+1).fill(0);
 for(let w=0;w<1<<E.length;w++){
  let k=0;
  for(let i=0;i<E.length;i++)k+=((w>>i)^(w>>a[i][0])^a[i][1])&1;
  h[k]++;
 }
 return [E.length,h];
}

const eq=(a,b)=>String(a)===String(b);
const add=(a,i,x)=>{while(a.length<=i)a.push(0);a[i]+=x;};
function mul(a,b){const p=[];a.forEach((x,i)=>b.forEach((y,j)=>add(p,i+j,x*y)));return p;}
function choose(n,k){let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x;}
function numerator(l){const p=[];for(let i=0;i<=l;i++)p.push(i%2?0:choose(l,i));return p;}
let checks=0,tables=0;
for(const n of [3,4,5,6])for(const m of [0,3,4,5])for(let t=0;2*t+m<=n;t++){
 const s=2*t+m;if(!s)continue;
 const pi=Array.from({length:n},(_,i)=>i);
 for(let i=0;i<2*t;i++)pi[i]=i^1;
 for(let j=0;j<m;j++)pi[2*t+j]=2*t+(j+1)%m;
 const [e,h]=histogram(n,pi);
 let p=[1],den=0;
 function addF(l,k){for(let k0=0;k0<k;k0++){p=mul(p,numerator(l));den+=l-1;}}
 addF(2,t*(n-s)+t*(t-1));
 if(m){
  addF(m,n-s);
  const g=m%2?1:2;
  addF(2*m/g,t*g);
  addF(m,m===4?1:(m-1)/2);
 }
 const shift=t+(m===4?1:0),exp=Array(e+1).fill(0);
 p.forEach((x,i)=>{if(x)exp[i+shift]=x*2**(e-den);});
 if(!eq(h,exp))throw Error([n,t,m,h,exp]);checks+=2**e;tables++;
}
console.log({checks,tables});

```
