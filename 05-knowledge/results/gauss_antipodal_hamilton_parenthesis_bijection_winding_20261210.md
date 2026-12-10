# Parentheses bijection for the antipodal Hamilton seam

2026-12-10. Gives a geometric strengthening of the [−1 versus +3 count identity](https://github.com/eliottcassidy2000/math/commit/9709789c46d6016329f7e81a1ece1a12efe2e8ee) and uses [Cauchy's endpoint series](https://github.com/eliottcassidy2000/math/commit/ce757401edf3c12aace547b5839361f6cccef1ec) for the rare-sector asymptotics. The bijection does not use the generating functions.

## The weighted seam in any three-step progression of unit difference

Let the steps on Z/n be integer representatives b−d,b,b+d with d>0, gcd(d,n)=1, and distinct reductions; ignore a loop if it occurs. Put H_+(u,v) for the polynomial of start-zero Hamilton paths ending at −(b+d), giving weights u and v to occurrences of b+d and b−d respectively, and giving weight one to the middle step. Define H_− for endpoint −(b−d). A nontrivial Hamilton path to 0 is not allowed.

At the + endpoint remove the all-(b+d) path if it exists, meaning gcd(n,b+d)=1. At the − endpoint remove the all-(b−d) path if gcd(n,b−d)=1. Then **the remaining polynomials are exactly equal after swapping u and v**. In the odd antipodal family b=−1,d=2 this identifies the entire +1 versus −3 step profile at endpoints −1 and +3, not just its unweighted coefficients.

Close a path at the appropriate endpoint by its missing incoming arc at 0. On a closed Hamilton cycle the sum of its n integer steps is a multiple of n. Since all steps equal b modulo d and n is invertible modulo d, that sum can only be n(b−d), nb or n(b+d). The extreme sums force constant-step cycles, precisely the two removed exceptions. In the middle sector the counts of b+d and b−d are equal.

Now read the cycle in its direction, treating b+d as an opening parenthesis, b−d as a closing parenthesis, and b as neutral. Match an opening to the first later closing that takes the relative balance back to zero. This is a canonical cyclic matching: cut anywhere at a minimum cumulative balance, use ordinary parentheses matching, and note that the first-return rule does not depend on the cut. It is also invariant under translating the Cayley cycle. Match the added incoming arc to its opposite-type partner; translate the head of the partner to 0 and delete that arc. This produces a path at the opposite endpoint. Repeating the construction restores the original path, since the matched pair is unchanged by the translation. If the first path used A openings and C closings, then the closed cycle has A+1=C, and deleting the matched closing gives A'=C and C'=A; neutral counts are unchanged. This proves the weighted identity and provides an explicit bijection without solving a counting recurrence. For b=−1,d=2 the all-+1 path always exists, whereas all −3 exists exactly when 3 does not divide n.

## Recovering all winding sectors in the original odd family

Take specifically steps −3,−1,+1 on odd n and lift endpoints e=1,…,n−1 to x=e if e is odd and x=e−n if e is even. For a path with integer step sum S, use parity-lift winding w=(S−x)/n. The classification is:

- w=+1: exactly the all-+1 path.
- w=−3: every path with odd endpoint e≥7, plus the all-−3 path at e=3 when 3∤n.
- w=−1: every other path.

Here is the cut argument. Draw the signed arcs on the circle and conserve net flux at every vertex. If S=e+kn, cuts numbered 0,…,e−1 have net k+1 crossings, and the other cuts have net k. This follows from the start at 0, the end at e, and the sum of all signed crossings being S. Since S is even and −3(n−1)≤S≤n−1, even e has k=0 or −2, and odd e has k=−1 or −3. At k=0 the +1 arcs on the positive-flux arc force the entire start-to-end path, so it is the all-+1 path.

For odd e and k=−1 the first e cuts have zero net flux. An occupied zero cut must have its +1 edge; two empty cuts would disconnect the underlying path. More generally, if +1 is the only forward step and the longest backward step has length m≥2, there cannot be m+1 consecutive occupied zero cuts. Number such a run r−1,…,r+m−1. To balance cut r, all possible backward origins r+1,…,r+m−1 already have outgoing +1 edges. Only r+m could contribute, by entering r, which is already entered from r−1. It follows that an initial zero-flux arc has at most 2m+1 cuts. In the equality case only its middle cut m could be empty. Inspect cut 1: the only possible reverse origin free of a +1 edge is m, which must enter 0 or 1. Vertex 0 is the start and 1 is already entered from 0, so neither works. Thus the initial zero-flux arc has length at most 2m. For m=3 this excludes odd e≥7 at k=−1.

At k=−3 and short odd e, the excess over the all-−3 step total is e−3. For e=1 this is impossible, and for e=3 all steps must be −3. For e=5 there would be exactly one −1 step. If 3 divides n it cannot bridge all three −3 components. Otherwise the other edges form two successive pieces of the single −3 cycle; to partition that cycle, their join must be the original −3 edge from the first piece to the second, not a −1 edge. This rules out e=5. For n=3, ignore the −3 loop and check the two remaining paths directly.

## Rare winding scale and replays

Let L=(n−3)/2, σ=(√5−1)/2, and A(z)=(1+z)²/[(1−z−z²)(1+z+z²)]. By the large-odd endpoint series the rare sector count is exactly [z^L](1+z)(z+z³A(z))/(1−z³). Its probability is asymptotic to 0.0731566408·(0.849287593)^L, dividing its simple Fibonacci pole by the previously derived total count. Conditioned on the rare sector, n−e=2+2j has limiting probabilities proportional to σ^j on j≢2 mod3. The constant-step exception becomes negligible under this conditioning.

The direct replay checks all start-zero antipodal paths through n=25, including both directions of the pairing and exchange of step counts, and tests 4,500 closed-component pairings across 324 small unit-difference progression boards.

```js
function step(d,n){if(d===1)return 1;if(d===n-1)return -1;if(d===n-3)return -3;throw Error("edge");}
function swap(path){
 const n=path.length,S=path.map((v,i)=>step((path[(i+1)%n]-v+n)%n,n));
 const b=S.map(t=>(t+1)/2),dir=b[n-1];if(!dir)throw Error("last step");
 let score=1,j=n-1;
 for(let i=1;i<n;i++){
  j=(j+dir+n)%n;score+=dir*b[j];
  if(!score){const start=path[(j+1)%n];return Array.from({length:n},(_,k)=>(path[(j+1+k)%n]-start+n)%n);}
 }
 throw Error("not balanced");
}
function check(n){
 const count=[0,0,0],stats=[0,0],rare=[];
 function dfs(x,used,S,path){
  if(path.length===n){
   const e=x,x0=e%2?e:e-n,w=(S-x0)/n;count[(w+3)/2]++;
   if((w===1)!==path.slice(1).every((v,i)=>(v-path[i]+n)%n===1))throw Error("all plus");
   if((w===-3)!==(e%2===1&&(e>=7||(e===3&&n%3!==0&&S===-3*(n-1)))))throw Error("rare");
   if(w!==-1||(e!==n-1&&e!==3))return;
   const Q=swap(path),R=swap(Q);
   if(new Set(Q).size!==n||Q.at(-1)!==(e===3?n-1:3)||R.some((y,i)=>y!==path[i]))throw Error("inverse");
   function prof(Z){return Z.slice(1).reduce((a,v,i)=>{const s=step((v-Z[i]+n)%n,n);a[(s+3)/2]++;return a;},[0,0,0]);}
   const a=prof(path),b=prof(Q);if(a[0]!==b[2]||a[1]!==b[1]||a[2]!==b[0])throw Error("weights");
   stats[e===3?1:0]++;return;
  }
  for(const t of [1,-1,-3]){
   const z=(x+t+n)%n;if(z===x||((used>>>z)&1))continue;
   dfs(z,used|1<<z,S+t,[...path,z]);
  }
 }
 dfs(0,1,0,[0]);return [n,count,stats];
}
console.log(Array.from({length:12},(_,i)=>check(3+2*i)));
function general(n,b,d){
 const pos=b+d,neg=b-d,mod=x=>(x%n+n)%n;
 if(new Set([mod(pos),mod(b),mod(neg)]).size!==3)return 0;
 let check=0;
 function rec(x,mask,P,T){
  if(P.length===n){
   const t=x===mod(-pos)?pos:x===mod(-neg)?neg:null;if(t===null)return;
   const C=[...T,t],sum=C.reduce((a,z)=>a+z,0);
   if(sum!==n*b){if(!C.every(z=>z===t)||(sum!==n*pos&&sum!==n*neg))throw Error("outer winding");return;}
   const dir=(t-b)/d,Q=C.map(x=>(x-b)/d);
   let j=n-1,k=1;
   for(let h=1;h<n;h++){j=mod(j+dir);k+=dir*Q[j];if(k===0)break;}
   if(k!==0||C[j]!==2*b-t)throw Error("parenthesis");
   let S=Array.from({length:n},(_,k)=>mod(P[mod(j+1+k)]-P[mod(j+1)]));
   if(new Set(S).size!==n||S.at(-1)!==mod(t-2*b))throw Error("transport");
   check++;return;
  }
  for(const s of [pos,b,neg]){const z=mod(x+s);if(!((mask>>z)&1))rec(z,mask|1<<z,[...P,z],[...T,s]);}
 }
 rec(0,1,[0],[]);return check;
}
const gcd=(a,b)=>b?gcd(b,a%b):a;
let boardCount=0,pathCount=0;
for(let n=3;n<=11;n++)for(let d=1;d<n;d++)if(gcd(n,d)===1)for(let b=0;b<n;b++){boardCount++;pathCount+=general(n,b,d);}
console.log({boardCount,pathCount});
```
