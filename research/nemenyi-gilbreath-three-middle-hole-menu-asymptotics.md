# How many one-sided hole menus need exactly three physical middles?

Let 3t≤D, and remove a nonempty set H⊆{1,…,t} from the raw menu [0,D]. Write N(t) for the number of hole sets whose two-output full rectangle can be realized with exactly three old middle values. The count is independent of D in this regime. From [the exact three-middle test](./weil-gilbreath-one-sided-hole-exact-three-port-difference-test.md), with r=min H it equals the number of H having a missing positive difference u≤r. The two endpoints are mandatory and do not alone cover a nonempty hole set. Put φ=(1+√5)/2 and ρ=φ/√5. Then
```
N(t) = φ^(t+3) [1 + O(exp(−c√t))], for an absolute c>0.
```
Thus only a fraction asymptotic to φ³(φ/2)^t of all hole menus have a three-middle bank. Among those that do, an asymptotic fraction ρ≈72.36% have **adjacent** holes. The familiar nonadjacent Fibonacci family is a minority. These are independent raw menus, not a frequency model of prime gaps.

## Counting marked menus exactly

For each fixed r and u≤r, count H with first hole r and no distance u. Beyond r, edges joining positions a distance u apart form u disjoint ordinary paths, one per residue class. Since r is included, its next neighbor r+u is forbidden if present; delete that first vertex from its path. The remaining path lengths are ℓ_1,…,ℓ_u, which sum to t−r−1 when t≥r+u. The count A(t;r,u) is the product of Fibonacci numbers F_(ℓ_i+2) (F_0=0,F_1=1). The total marked count counts an H once for each missing distance it has.

Set C=φ²/√5. For fixed r,u, Binet's formula gives φ^(-t) A(t;r,u)→φ^(-r-1) C^u. Uniformly in r,u we have A(t;r,u)≤(2/φ)^u φ^(t-r): the bound F_(ℓ+2)≤(2/φ)φ^ℓ follows by induction with bases ℓ=0 and 1. The contribution from r>√t is exponentially small in √t after normalization, by summing r(2/φ²)^r. On r≤√t every path length is at least √t−3; the relative Binet errors there are O(√t·φ^(-2√t)), uniformly. Summing the limits is therefore valid with a stretched-exponential error. Switching the two sums,
```
sum_{u≥1} sum_{r≥u} φ^(-r-1) C^u
  = φ sum_{u≥1} (C/φ)^u
  = φ³.
```

## Distinguishing menus from marked menus

For u≠v≤r≤√t, impose absence of distance u and choose uniformly from the resulting family. Two positions x,x+v in the unconstrained interior can both be made holes while their distance-u neighbors are all kept. This prescription affects at most six sites. It extends every admissible assignment outside those sites (the two occupied sites have all their distance-u neighbors inside), and hence has conditional probability at least 2^(-6). Choose interior x with x−u>r and x+v+u≤t. A greedy packing of these translated six-site sets gives Ω(t) disjoint choices: each choice conflicts with at most 36 possible shifts. Conditioning on the earlier sets not realizing the prescription does not worsen its uniform conditional lower bound on the current one. No distance v forces every gadget to fail. Thus a second absent distance costs exp(−c' t) relative to the first, uniformly in this range. After summing pairs and adding the already bounded tail r>√t, the first moment differs from the unmarked count by O(φ^t exp(−c√t)).

In particular almost every counted menu has a unique missing distance in [1,r]. Its limiting distribution is P(u)= (1−ρ)ρ^(u−1). Absence of distance 1 is exactly nonadjacency; its limiting share is 1−ρ. Among qualifying menus with a unique missing u, the probability r=u tends to 1−1/φ, independent of u in the limit. By the exact bank list, that is the limiting fraction with a unique choice of third middle; the rest have two. This is a genuine distinction between raw hole count and the number of physical witnesses, even though the Boolean seam itself needs only one fresh state.

## Replay

This reproduces 246 qualifying sets at t=10, and gives 42,388 at t=20 versus 64,240 marked pairs. The normalized marked sum at t=240 is 4.2360681055, compared with φ³=4.2360679775. Finite enumeration checks the path formula; the asymptotics use the proof above, not curve fitting.

```js
const F=[0n,1n]; for(let j=2;j<=300;j++)F.push(F[j-2]+F[j-1]);
function arm(t,r,u){
 let c=1n;
 for(let v=1;v<=u;v++){
   let len=Math.max(0,1+Math.floor((t-r-v)/u));
   if(v===u&&len>0)len--;
   c*=F[len+2];
 }
 return c;
}
function total(t){let s=0n;for(let r=1;r<=t;r++)for(let u=1;u<=r;u++)s+=arm(t,r,u);return s;}
function exact(t){
 let count=0,sum=0;
 for(let x=1;x<(1<<t);x++){
  const r=32-Math.clz32(x&-x);let k=0;
  for(let u=1;u<=r;u++)if(!(x&(x>>>u)))k++;
  if(k){count++;sum+=k;}
 }
 if(BigInt(sum)!==total(t))throw Error("Fibonacci count");
 return {t,count,sum};
}
const phi=(1+Math.sqrt(5))/2;
return {exact:[6,10,14,18,20].map(exact),
 first:[10,20,40,80,120,160,240].map(t=>[t,String(total(t)),Number(total(t))/phi**t]),
 limit:phi**3};
```
Run as a JavaScript function body.
