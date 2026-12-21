# Indexed parity credit cuts the finite Gilbreath cap cover

**PROVED** optimality in a specified parity-and-span edge model; **FINITE-EXACT** census. This extends [Euler's boundary-crossing cap cover](https://github.com/eliottcassidy2000/math/blob/0e48411935c272ad3d320c1fc3fb54ec590f0a51/research/euler-gilbreath-cap-cover-exact-boundary-crossing-cost.md) and the [variable-cap certificate](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md). **Extra premise:** each sparse witness prime has a correctly supplied rank in the actual consecutive prime list and the intervening indexed half-gap parities are correct. A primality proof alone does not verify that rank. This improves the cap-witness list under those premises, not the total cost of establishing indexing or parity.

Let a_i=(p_(i+1)−p_i)/2; let m_i=1 on odd half-gaps and 2 on even ones. Each a_i−m_i is a nonnegative even integer. From a single indexed prime span [p_i,p_j], we can compute the total extra E(i,j)=(p_j−p_i)/2−sum_(i<=k<j) m_k, even without knowing the individual half-gaps. In particular every a_k≤m_k+E(i,j), and for each k that bound is attained by one parity-compatible positive integer tape with the same span, by putting all extra at k. No claim is made that the maximizing tape is prime-realizable.

For a cap schedule B_k on each indexed gap, an edge from prime index i to j certifies all gaps in that interval iff
```
E(i,j) <= min_(i<=k<j) (B_k − m_k)
```
in this relaxation. Restricting to any subinterval preserves the test: the extra sum cannot increase and the minimum slack cannot decrease. Therefore farthest-feasible greedy minimizes the number of jumps, even for a variable cap and edges crossing a prescribed prefix endpoint. For completeness, if a competing path is farther at the next step from a point at or before the greedy point, the suffix of its edge starting at the greedy point is still feasible, contradicting farthest reach. If prescribed endpoints are already verified, insert any skipped ones in a crossing for free; both subedges remain feasible. The minimal extra prime workload in that convention is the sum of minimum segment jump counts minus the number of preverified right endpoints.

On the published schedule on the first million half-gaps, using the same start index 4,009 and final index 1,048,576:
| model | forced-boundary jumps | crossing jumps |
|---|---:|---:|
| Earlier raw span rule | 119,743 | 119,743 |
| Indexed parity credit | 100,484 | 100,479 |

The eight indexed segment counts are 515, 916, 2,037, 3,209, 6,030, 11,651, 24,090, and 52,036. With all eight right endpoints already verified the minimum extra prime workload is **100,476**, versus **119,735** for the earlier rule, a saving of **19,259** under this additional rank/parity premise. The unconstrained greedy path hits none of the seven internal boundaries. An actual jump from 5,803,841 to 5,804,069 spans 228 integers at cap 77: its 27 half-gaps sum to 114, and 13 are even. Their guaranteed minimum sum is 40, so the excess is 74, and each half-gap is at most 76. This is why using only unindexed span left information unused.

No result on unbounded prime gaps or Gilbreath follows; this is a different component from the computation of true height marks. It is also independent of whether the leading-wall proof uses the direct binary-row seam or later parity tails.

## Replay
```js
console.log((()=> {
const N=1048576,M=16290089,c=new Uint8Array(M+1),p=[];
for(let q=3;q*q<=M;q+=2)if(!c[q])for(let t=q*q;t<=M;t+=2*q)c[t]=1;
for(let q=3;q<=M;q+=2)if(!c[q])p.push(q);
const E=new Int32Array(N+1),V=new Int32Array(N+1);
for(let i=0;i<N;i++){let a=(p[i+1]-p[i])/2;E[i+1]=E[i]+a-(a&1?1:2);V[i+1]=V[i]+(a&1?0:1);}
const split=[4009,7884,15395,30747,61514,125575,256613,518330,1048576],C=[36,43,43,57,66,74,77,77];
function cover(excess){
 let out=[],total=0,best=null;
 for(let s=0;s<C.length;s++){
 const B=C[s],end=split[s+1];let at=split[s],jumps=0;
 function ok(i,j){return excess?E[j]-E[i]+1+(V[j]>V[i])<=B:p[j]-p[i]<=2*B}
 while(at<end){let j=at+1;if(!ok(at,j))throw Error("single gap exceeds cap");
 while(j<end&&ok(at,j+1))j++;
 if(!best||p[j]-p[at]>best[0])best=[p[j]-p[at],at,j,p[at],p[j],B];
 at=j;jumps++;}
 out.push(jumps);total+=jumps;
 }
 return {out,total,best};
}
function cross(){
 let at=split[0],end=split.at(-1),jumps=0;const path=[at];
 const cap=new Uint8Array(N);
 for(let i=0;i<C.length;i++)cap.fill(C[i],split[i],split[i+1]);
 while(at<end){let j=at,slack=Infinity;
 while(j<end){const mn=1+(V[j+1]>V[j]);const s=Math.min(slack,cap[j]-mn);
 if(E[j+1]-E[at]>s)break;
 slack=s;j++;}
 if(j===at)throw Error("uncovered");
 at=j;jumps++;path.push(j);
 }
 return {jumps,hit:split.filter(x=>path.includes(x)),longest:path.reduce((m,j,i)=>i?Math.max(m,p[j]-p[path[i-1]]):m,0)};
}
return [cover(false),cover(true),cross()];
})());
```
