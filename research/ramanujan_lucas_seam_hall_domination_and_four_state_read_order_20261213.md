# The busiest Lucas seam survives every raw read order, but four states suffice

The [peak-cut theorem](https://github.com/eliottcassidy2000/math/commit/04d34b6ae2617bae1fa0e59e2491ac18483095b3) finds the busiest *physical* Lucas cut. [Fermat's threshold decoder](fermat_gilbreath_middle_seam_rank_and_fair_path_swaps_20261213.md) and [Littlewood's continuation states](https://github.com/eliottcassidy2000/math/commit/d5f445e6d78feb48b1b582e99f19328e3b9ca39d) already separate active intervals from what one side must report. This note compares every fixed order of the named raw marks, including two-ended and core-last orders. Adjacent archive controls: [mixed-direction loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) and [readout versus complete state recovery](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/shifted-rule90-universal-word-reversible-seed-frontier.md).

## 1. No arbitrary order lowers the raw active-window profile

Take any family of intervals on n physical sites, with arbitrary nonnegative weights. A window is active at a temporal cut when at least one of its sites has been read and at least one remains unread. For any read permutation there is a **bijection** from physical cuts to temporal cuts such that every interval crossing the physical cut is active at its assigned temporal cut. In particular every order's sorted raw-load profile dominates the left-to-right profile coordinatewise. This includes peak, total, and all top-k-load sums.

Here is the Hall argument, in a form that works on any forest. Assign each physical edge uv all temporal cuts between the read times of u and v. Take any subset of edges. Decompose the union of their available cuts into maximal consecutive runs. For a run of length r, edges whose available interval is in that run have both endpoints among at most r+1 sites. Since these edges form a forest, at most r fit. Summing over runs proves Hall, so distinct temporal cuts can be chosen. For the physical path there are n−1 cuts and the injection is a bijection. A physical interval crossing the cut between u and u+1 contains both points; it is therefore active when their read times are separated. The forest condition is sharp for this general matching property: read the vertices of any cycle contiguously, leaving at most k−1 available cuts for its k edges.

For a Lucas band the exact maximum over physical cuts from the archive is the number of submasks of n−a at most a−2. It is therefore also the sharp minimum peak over *all* raw read orders. This raw coupling does not bound the memory of a decoder allowed to merge different continuation functions.

## 2. The four-start cone nevertheless needs only four states, not six

Use the unrestricted marked chart on n=42 slots with length 36 and starts 0,2,4,6. Factor out the product J of the common core at physical slots 6,…,35. Let A,B,C be the ANDs of the three left consecutive two-slot blocks, and D,E,F the three right blocks. The remaining function is
```
G(A,B,C,D,E,F)=ABC ⊕ BCD ⊕ CDE ⊕ DEF.
```
The same map applies for any interval length a≥3s and four starts 0,s,2s,3s: the core has a−3s slots, and the six wing blocks each have s slots. If s is a power of two, the four starts are exactly the submasks of 3s. No data assumption on the marks is used.

**Sharp result.** The smallest read-once width over all fixed raw orders is four continuation states. Read wing blocks in order F,C,E,B,D,A, then the common core. At n=42 the named left-to-right order needs six. Thus a different read order saves one state bit (from three bits to two), even though the raw peak cannot decrease.

For the lower bound, fix the common core and all but one bit from each wing block to 1. Any order on the 42 marks now induces some order on six variables for G. At the cut after the first three variables, the 20 possible read sets have respectively 4,5,6 distinct residual Boolean functions in 6,6,8 cases. To check these counts, for each zero set Z inside the read set S delete any monomial meeting Z, remove the other variables in S from survivors, and cancel duplicate products in pairs. Distinct remaining multilinear polynomials are distinct functions on the unread Boolean cube. Thus at least four states are necessary for any fixed order on the raw marks.

For the upper bound, process a wing block consecutively before starting the next. Let U be the current set of residual polynomials on block variables after the completed blocks. Inside a partially read block b, the possibilities are U with b substituted by the AND of its still-unread bits (if all read bits were 1), or those from U with b=0. The substitution by a nonempty AND is injective on functions, including those independent of b. Thus the partial-block width is |U ∪ {f|_(b=0) : f∈U}|. For the order given above the partial/completed widths are
```
F:2/2, C:4/4, E:4/4, B:4/4, D:4/4, A:4/2.
```
These bounds are independent of the wing block size s. Reading the common core afterwards requires at most two states. By contrast, after the first raw slot of D in the physical order of the 42-site chart there are six distinct residuals. The same actual prime-derived cone is much easier with the *known* cold mark at slot 6 (which immediately makes the entire product zero). This proof computes decoder states in the unrestricted chart, not a new coldness theorem for primes.

## Replay

The code verifies the 20 residual counts and partial-block table, the physical-order six-state control with all 42 positions, and raw cut assignment in every order on paths of size 2 through 7.

```js
const wt=x=>{let j=0;while(x){x&=x-1;j++;}return j;};
const terms=[7,14,28,56];
function state(S,Z,mon=terms){let F=[];for(const e of mon)if(!(e&Z)){
 const t=e&~S,i=F.indexOf(t);if(i<0)F.push(t);else F.splice(i,1);}
 return F.sort((a,b)=>a-b).join();
}
function residual(S,mon=terms){let R=new Set();for(let Z=S;;Z=(Z-1)&S){R.add(state(S,Z,mon));if(!Z)break;}return R;}
function partial(S,j){let R=residual(S);for(let Z=S;;Z=(Z-1)&S){R.add(state(S|(1<<j),Z|(1<<j)));if(!Z)break;}return R.size;}
let lo=Infinity,hist={};for(let S=0;S<64;S++)if(wt(S)===3){let w=residual(S).size;lo=Math.min(lo,w);hist[w]=(hist[w]||0)+1;}
let S=0,table=[];for(const j of [5,2,4,1,3,0]){let before=partial(S,j);S|=1<<j;table.push([j,before,residual(S).size]);}
if(lo!==4||table.some(x=>x[1]>4||x[2]>4))throw Error("four states");
let physical=[0,1,2,3,4,5].flatMap(j=>[2*j,2*j+1]);physical.splice(6,0,...Array.from({length:30},(_,i)=>12+i));
let Q=0,core=0,corePrefix=[],fixedWing=[63,252,1008,4032];
for(let i=0;i<physical.length;i++){const j=physical[i];if(j<12)Q|=1<<j;else core++;
 let R=residual(Q,fixedWing);if(core)R.add("");
 corePrefix.push(R.size);}
if(Math.max(...corePrefix)!==6||corePrefix[36]!==6)throw Error("physical width");
const perm=t=>t.length?t.flatMap(x=>perm(t.filter(y=>y!==x)).map(a=>[x,...a])):[[]];
let hall=0;for(let n=2;n<=7;n++){
 let all=Array.from({length:n},(_,i)=>i);
 for(let P of perm(all)){
  let pos=all.map(x=>P.indexOf(x)),E=all.slice(1).map(x=>[x,Math.min(pos[x-1],pos[x]),Math.max(pos[x-1],pos[x])-1]).sort((a,b)=>a[2]-b[2]);
  let u=new Set();
  for(let [j,l,r] of E){while(u.has(l))l++;if(l>r)throw Error("no Hall cut");u.add(l);
   for(let s=0;s<j;s++)for(let t=j;t<n;t++){let v=pos.slice(s,t+1);if(Math.max(...v)<=l||Math.min(...v)>l)throw Error("crossing");}
  }
  hall++;
 }
}
console.log({hist,table,hall,physicalPeak:Math.max(...corePrefix)});
```
