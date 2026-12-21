# Cancel the middle comparison in Gilbreath multistep mass certificates

The [two-append matching certificate](https://github.com/eliottcassidy2000/math/blob/002fee8d6e7b83c2783ce7e81042fd02d5616d78/research/gilbreath-two-step-uniform-right-edge-matching.md) suggests a binomial array for further appends. Two difference layers admit a stronger **integer** certificate. There is an exact dyadic extension when the final strip lies in {0,1,2}.

Let D be adjacent absolute difference, so after k right-edge appends the old edge d equals D^k z, with z the new edge. At k=2, the reverse triangle inequality gives
```
d_i = ||z_i-z_(i+1)| - |z_(i+2)-z_(i+1)|| <= |z_i-z_(i+2)| <= z_i+z_(i+2).
```
No assumption on the entering gaps is used. Thus the best disjoint two-endpoint packing is an ordinary weighted matching on **two independent paths**, one for each index parity. For any suffix, put a weight d_i on edge (i,i+2) wholly inside the suffix. The sum of final heights is at least the sum of those two matching optima, computed by F_i=max(F_(i+2),d_i+F_(i+4)) on each lane. This dominates the earlier fractional binomial-column bound at k=2: the canceled middle removes its nonnegative load, and the two-path fractional matching has an integral optimum (equivalently the interval-incidence constraints on each lane are totally unimodular). On long constant d=1, the old binomial-column LP pays only N/4+O(1) for N columns (sum its loads), whereas skip matching pays N/2+O(1), and the repeating 0011 final strip attains the new scale.

For any k>=2, applying the same reverse triangle step to D^(k-2) z and then the adjacent-difference Lipschitz estimate yields
```
d_i <= sum_(j=0..k-2) binom(k-2,j) |z_(i+j)-z_(i+j+2)|.
```
The induced linear packing has weight polynomial (1+t)^(k-2)(1+t^2), coefficientwise no larger than the old (1+t)^k with the same reads. The two-step method bounds mass in the twice-folded edge; it does not by itself certify its lack of overloads.

## Exact cap-two dyadic comparison

On a final strip z with entries in {0,1,2}, the output of any single cone D^k z is odd exactly when its usual Pascal XOR parity is one. If that cone contains a 1 and the output is even, the output is **zero**. If the entire cone is even, divide by two and use ordinary XOR.

Proof of the additional claim: a height 2 can only arise from children 0 and 2. By induction the child of height 2 must have its whole source interval even. The only input outside that interval is one endpoint of the parent cone. If it were odd, its coefficient 1 in Pascal parity would make the parent odd, contradiction. Thus a height 2 certifies that the entire cone was even. This proves the classification, including the base at depth zero.

Consequently for k=2^r and cap two, only the two endpoint parities and the Boolean presence of a 1 in the whole interval matter, and
```
D^k z_i <= |z_i-z_(i+k)| <= z_i+z_(i+k).
```
The integer mass observer now splits into **k independent stride-k paths**. The cap matters: the strip (3,1,0,0,3) gives height 2 after four differences despite identical endpoints. Thus the binary Frobenius law cannot be lifted by replacing XOR with absolute difference on a general cap-three tape.

## Four actual old-edge fixtures

Taking at most 209 right-edge entries from the actual prime prefix, the two-fold mass lower bounds are 5, 102, 79 and 790 at ending primes 29, 11,116,307, 15,203,963 and 20,831,761, respectively. These are bounds for the twice-folded window for any two entering gaps, not for a third append unless its overload conditions are proved separately. No finite check here proves infinite prime renewal.

```js
function apex(a){
 a=a.slice();
 for(let n=a.length-1;n>0;n--)
  for(let i=0;i<n;i++)a[i]=Math.abs(a[i+1]-a[i]);
 return a[0];
}
for(const k of [2,4,8])for(let j=0;j<3**(k+1);j++){
 const a=[];let q=j;for(let i=0;i<=k;i++){a.push(q%3);q=Math.floor(q/3);}
 const actual=apex(a),p=(a[0]^a[k])&1;
 const expected=p||(!a.includes(1)?Math.abs(a[0]-a[k]):0);
 if(actual!==expected||actual>Math.abs(a[0]-a[k]))throw Error("cap two");
}
if(apex([3,1,0,0,3])!==2)throw Error("cap three countermodel");
function edge(p,R){
 let first=Math.max(3,p-30000),mark=new Uint8Array(p-first+1);
 for(let j=2;j*j<=p;j++){
  let prime=true;for(let q=2;q*q<=j;q++)if(j%q===0){prime=false;break;}
  if(prime)for(let i=Math.max(j*j,Math.ceil(first/j)*j);i<=p;i+=j)mark[i-first]=1;
 }
 let P=[];
 for(let q=p;q>=first&&P.length<=R;q-=2)if(!mark[q-first])P.push(q);
 P.reverse();let a=P.slice(1).map((x,i)=>(x-P[i])/2),d=[];
 while(a.length){
  d.push(a.at(-1));
  for(let i=0;i<a.length-1;i++)a[i]=Math.abs(a[i+1]-a[i]);
  a.pop();
 }
 return d;
}
function stride(d,k){
 let s=new Int32Array(d.length+2*k);
 for(let i=d.length-1;i>=0;i--)s[i]=Math.max(s[i+k],d[i]+s[i+2*k]);
 return s.slice(0,k).reduce((s,x)=>s+x,0);
}
for(const [p,v] of [[29,5],[11116307,102],[15203963,79],[20831761,790]])
 if(stride(edge(p,209),2)!==v)throw Error("prime-edge reserve");
```
