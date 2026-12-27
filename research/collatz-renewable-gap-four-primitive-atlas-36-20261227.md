# A prefix-free renewable gap-four paired Collatz gate atlas through 36 steps

Let T be the positive shortcut. A gap-four gate of length k is a dyadic source cylinder x=r mod 2^k on which the two starts x,x+4 have both ballot parity words (all prefix multipliers >=1), equal final odd count a, and outputs F(x),F(x)+4. Here F(x)=(3^a x+C)/2^k. A gate is primitive if no strictly shorter positive prefix is also such a gate on the same cylinder. This definition treats the two starts as ordered, rather than swapping them if they cross.

## 1. Exact census

The first gate is at 11 steps: r=539, a=7, C=2903, with second carry 2347. The first 14-step layer has exactly three, with (r,C,C_second)=(9371,34447,21251),(411,36751,23555),(2299,34159,20963); all have a=9. These are exact finite physical gates, not indefinite positive trajectories.

The complete joint ballot census through k=36 visits 20,257,517 live source prefixes and gives 83,569 primitive gates:

| k | all gates | primitive gates | both-ballot prefixes |
|---:|---:|---:|---:|
|11|1|1|18|
|14|3|3|84|
|17|5|5|330|
|19|11|11|1026|
|20|12|12|1677|
|22|65|64|4850|
|23|36|36|7889|
|24|6|6|11248|
|25|219|213|22496|
|26|118|118|36615|
|27|27|27|52090|
|28|648|625|104180|
|29|365|365|170830|
|30|2933|2892|341660|
|31|3108|2967|581695|
|32|1491|1425|884165|
|33|11802|11543|1768330|
|34|12253|11679|2967578|
|35|7202|6746|4432474|
|36|46026|44831|8864948|

All unlisted 1<=k<=36 have no gate. This includes the first gate and the three 14-step gates, independently of any single example. The gate identity is exact: C-C_second=4(3^a-2^k). A leaf present after a shorter gate does not count as primitive; e.g. the repeated 11-step gate at length 22 is nonprimitive.

### Replay

At a depth k, keep the actual affine states of x+2^k u and x+4+2^k u as y+3^a u and z+3^b u from the current source residue x. When choosing the next bit v, add v*3^a, v*3^b before taking the physical step. Prune exactly when either prefix multiplier drops below one. That prunes no admissible continuation. When a=b and z-y=4, the gap is four for all future source parameters and this is a gate. The flag marks earlier gates on the current prefix only.

```js
const K=36,p2=Array.from({length:K+1},(_,j)=>2n**BigInt(j)),
 p3=Array.from({length:K+1},(_,j)=>3n**BigInt(j)),
 rows=Array.from({length:K+1},()=>({all:0,prim:0,alive:0}));
function walk(k,y,z,a,b,seen){
 if(k===K)return;
 for(let u=0n;u<=1n;u++){
  let Y=y+u*p3[a], Z=z+u*p3[b],
   e=Number(Y%2n), f=Number(Z%2n), A=a+e,B=b+f,t=k+1;
  if(p3[A]<p2[t]||p3[B]<p2[t])continue;
  let yy=e?(3n*Y+1n)/2n:Y/2n,zz=f?(3n*Z+1n)/2n:Z/2n,
   gate=A===B&&zz-yy===4n;
  rows[t].alive++;
  if(gate){rows[t].all++;if(!seen)rows[t].prim++}
  walk(t,yy,zz,A,B,seen||gate);
 }
}
walk(0,0n,4n,0,0,false);
console.log(rows);
```

## 2. Exact 2-adic information geometry

Each primitive gate cylinder is disjoint from all the others in the prefix tree, by definition; no primitive gate can extend a shorter gate. Restricted to its dyadic cylinder, F(r+2^k u)=F(r)+3^a u is a bijective affine map to Z_2. Its inverse phi_g(y)=(2^k y-C)/3^a is a 2-adic contraction with ratio 2^(-k), and maps all Z_2 onto that cylinder. Thus arbitrary gate scripts are exactly an iterated function system with disjoint first-level images. They are **not** independently chosen real positive seeds.

Let n_k be the primitive counts through 36 in the table. Finite scripts with total clock t have exactly f_t distinct named dyadic cylinders of that horizon, where

    sum_{t>=0} f_t z^t = 1/(1-sum_k n_k z^k).

This follows from the unique prefix parse and full affine onto property of each gate; no dyadic holes are left within a prescribed script cylinder. Since gcd(11,14)=1, the positive least root rho of sum n_k rho^k=1 is the unique root of smallest modulus and is simple. Equality in the triangle inequality on its circle would force all z^k/rho^k to equal 1, hence z=rho. The pole residue yields

    f_t ~ [sum_k k n_k rho^k]^(-1) rho^(-t),
    rho = 0.711367535222...,
    prefactor = 0.032946104805....

The infinite-script set is a compact subset of Z_2 of Hausdorff dimension s=-log_2(rho)=0.491332959457... for this **finite** atlas. For the 28-step cutoff one gets 1,121 primitive gates and dimension 0.402824505026; the three fixed 14-step gates alone give log_2(3)/14=0.113211607194....

For completeness the dimension follows directly: level-m cylinders cover the set, and their s'-dimensional content is (sum n_k 2^(-s'k))^m ->0 for s'>s. Give each branch the probability 2^(-s k). For a depth-N 2-adic ball, cut every script at its first cumulative length >=N. Such cut cylinders lengths lie in [N,N+35] and at most 2^35 of them lie in any depth-N ball; each has mass at most 2^(-s N), giving the mass distribution lower bound. Every finite script has an actual positive integer realization, since its cylinder contains arbitrarily large positive ordinary integers. The infinite 2-adic scripts form an uncountable set but need not contain any ordinary positive integer.

The exact one-gate Haar mass is K=sum n_k 2^(-k)=0.0007804612250765786. Thus the Haar mass of reaching m consecutive gates in this bounded atlas is K^m. This is an exact cylinder measure, not a probabilistic assertion about the orbit of a fixed integer. The unrestricted gate atlas could have larger dimension; the number quoted is exact only at this cutoff.

## 3. Arbitrarily long first physical joins, and the ordinary-integer limit

For any finite script append any one of the [five 34-step terminal merge pairs](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654). It gives precisely one positive source residue cylinder modulo 2^(total gate lengths+34). Gap four is retained at all intermediate checkpoints. An earlier equal-clock meeting would persist forever under T and contradict the later gap-four checkpoint, or, in the last gate, its verified first-meeting property. An earlier unequal-clock crossing between states on opposite paths has different affine slopes in the source parameter because equality of 3^a/2^t and 3^b/2^u implies t=u. Each pair of distinct-clock states therefore excludes at most one source parameter. Avoid a finite set by choosing sufficiently large positive members. Every prefix slope is >=1 with nonnegative additive offset; neither trajectory drops below its own start. This realizes arbitrary finite variable-length first joins, not an infinite ordinary input.

On positive states every whole gate has strictly positive offset and slope >1 (equality of nontrivial powers 3^a and 2^k is impossible). Consequently an eventually periodic infinite gate script cannot be realized by a positive integer: the periodic block's composition has the form (P x+C)/Q with P>Q, C>0. Its unique 2-adic periodic fixed point is -C/(P-Q) <0 as a rational real number. A preperiod of positive operations cannot lead to that negative value. Nonperiodic ordinary positive realization remains open; even proving existence for this tiny atlas would give a divergent Collatz orbit. No claims about universal computation follow from the size of the script alphabet.

## 4. Structural links

The [first ballot five-merge certificate](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654) is an exit collision, whereas a renewable gate is a separation return. The [finite-history exact ballot occupancy bound](https://github.com/eliottcassidy2000/math/commit/1fdfc0fb70466ed3105d238e414af7d1c3c9a91c) constrains histories and is not equivalent to this address-set dimension. The [physical cooling first-meeting test](https://github.com/eliottcassidy2000/math/commit/1586710b886ff7c4ff210eb2dc7a6cf91876b0f8) motivates the affine exclusion of earlier crossings. The [Perron run-word tilers](https://github.com/eliottcassidy2000/math/commit/487440876) are another variable-length literal tiling mechanism; here unique parse is earned by primitive dyadic prefix exclusion, not assumed from a count recurrence.

The classical parity-cylinder correspondence is in [Lagarias' 1985 survey](https://web.williams.edu/Mathematics/sjmiller/public_html/372Fa15/addcomments/Lagarias_3x%2B1AndItsGeneralizations.pdf). The census and gate geometry do not resolve Collatz or Gilbreath.
