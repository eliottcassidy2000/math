# Linked row-174 swaps cost a sixth fixed guard, but not a third adaptive guard

Use the eight-prime panel Q={3,5,7,11,13,61,809,5897}. Extend the [twelve-adjacent-edit submodel](https://github.com/eliottcassidy2000/math/blob/99960e64825d09fbfcc6ce6b42eba7144cf9e74e/research/nemenyi-row174-five-mixed-interval-guards-adjacent.md) to all compatible superpositions with [Littlewood's two linked witnesses](https://github.com/eliottcassidy2000/math/blob/0ecf009aed6b7f972f6a0958b1302ee637799a24/research/littlewood-row174-one-erasure-twenty-test-lower.md). These two extra switches move cuts {5417989,5417990} by +2 and {5417993,5417994,5417995} by −2 in half-gap sums. Both have sole Q rejector 3. The displacement blocks of the fourteen switches are mutually disjoint. This is a submodel, not the full coarse tape.

**Fixed guards.** Six interval-sum residues mod 3 are necessary and sufficient against loss of any one Q test or interval report. Ten singleton-edited cuts and the two new disjoint displacement blocks must each receive an endpoint, so there must be at least six intervals. The following bank pairs blocks or single cuts with different sole rejectors:
```
1319937 1319938
1319943 1319945
5417988 5417989
5417991 5417992
5417995 5850968
6957867 6957875
```
If Q is intact, it rejects any shifted cut. If a Q test is lost, the only remaining shifts have its sole-rejector label, and every guard can have at most one moving endpoint. Thus the bank separates every nonzero superposition left by Q, irrespective of its row.

At six intervals exactly one endpoint is required in each of the twelve blocks or singleton cuts. For any representative choices the adjacent pairing minimizes total span by the odd-cut lower bound. The two new representatives occur respectively as the sixth and ninth marks, so use the leftmost representative of the positive block and rightmost of the negative block to minimize total span: **432986**. After the negative block an odd number of marks have appeared, forcing a span at least 5850968−5417995 = **432973**. The same bank attains both.

**Feedback after an announced erasure.** Surprisingly, **two interval guards still suffice and are necessary** if their choice can depend on which Q test was lost. If it was not 3, the earlier singleton-cut argument applies. If it was 3, pair the distant positive singleton at 1319938 with the negative linked block (use cut 5417995), and pair the other positive singleton at 5417992 with the positive linked block (use cut 5417989). The first check detects either nonzero switch in its opposite-sign pair. With both reports matching, the only nonzero rival left is the simultaneous switch of the two local positive edits. They cancel at target depth, not at the input: direct exact replay finds **no nonbinary row-174 cell** in their whole affected collar. This rival is therefore harmless. One guard cannot suffice because four distinct blocks or cuts are individually bad when 3 is erased, and an interval has only two ends. Thus the adaptive budget stays ten total attempts while the fixed budget rises from thirteen to fourteen.

## Cancellation replay
The verified actual row is binary outside the affected collar because all source gaps there are unchanged. The following code explicitly checks that the collar includes every potentially changed row-174 cell.
```js
const N=5418300,L=93700000,S=new Uint8Array((L>>1)+1),P=new Int32Array(N+1);
let n=0;
for(let p=3;p<L&&n<=N;p+=2)if(!S[p>>1]){
 P[n++]=p;
 if(p*p<L)for(let q=p*p;q<L;q+=2*p)S[q>>1]=1;
}
if(n!==N+1)throw Error(n);
const D=174;
const band=x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);
function fac(n){let out=[];for(let p=2;p*p<=n;p++)if(n%p===0){
 out.push(p);while(n%p===0)n/=p;
}if(n>1)out.push(n);return out;}

const edits=[[5417988,2],[5417990,-2],[5417991,2],[5417992,-2]];
const start=5417800,stop=5418175;
const a=Array.from({length:stop-start},(_,k)=>(P[start+k+1]-P[start+k])/2);
for(const [i,s] of edits){
  const k=i-start; const x=a[k]; a[k]+=s;
  if(band(x)!==band(a[k]))throw Error("band");
}
if(start>edits[0][0]-D||stop-D-1<edits.at(-1)[0])throw Error("collar");
for(let t=0;t<D;t++)for(let k=0;k<a.length-t-1;k++)a[k]=Math.abs(a[k]-a[k+1]);
if(a.slice(0,a.length-D).some(x=>x>1))throw Error("nonbinary");
```
