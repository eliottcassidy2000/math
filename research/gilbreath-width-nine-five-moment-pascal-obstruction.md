# Five equal moments still miss the Gilbreath apex at every width from nine

The [signed Pascal padding construction](https://github.com/eliottcassidy2000/math/blob/8698d314bd1aff2df7719d003601b94ed2ddfaf8/research/gilbreath-ideal-moment-aliases-pascal-padding.md) extends beyond three moments. The following two width-nine half-gap templates have the same endpoints, span, full comparison signs including ties, and first five cumulative moments, but different apices:

    67,83,1,46,2,46,1,156,61   → 52
    67,80,8,35,16,35,8,153,61  → 22.

Their six unpinned sites are symmetric about 198. The two radius sets {1,47,48} and {8,43,51} have equal sums of squares and fourth powers. Thus odd centered moments vanish, even centered moments through four agree, and expansion about the common center gives the first five raw moments. This is an ideal six-site moment collision. Six moments, by Newton identities on the six sorted free sites, are therefore necessary and sufficient in the worst case at width nine with these other marks.

For padding, use the same large common half-gap at each append as in the linked argument, larger than the sum of all old right-edge entries on either tape. This preserves old signs, adds matching positive signs, and adds the same cumulative site to both patterns. The new apex difference after t appends is (−1)^t P(t); the reversed old right-edge difference is

    (30,−14,14,−8,14,−15,7,3,0).

In the linked rising-binomial formula P has degree seven. Its forward differences at zero are

    (30,1,33,59,84,65,25,3).

Hence its Newton expansion in binom(t,j) has positive coefficients, so it cannot vanish at any nonnegative integer t. This propagates the five-moment obstruction to every width at least nine. At any chosen width one may then scale both tapes to agree modulo any fixed precision and at any finite bank of wheels and make them all-prime admissible. This does not assert consecutive-prime realization.

```js
const W=[[67,83,1,46,2,46,1,156,61],[67,80,8,35,16,35,8,153,61]];
function read(w){
 let S=[0],R=[],s="",a=w.slice();
 for(const x of w)S.push(S.at(-1)+x);
 while(a.length){R.push(a.at(-1));a=a.slice(1).map((x,i)=>{s+=1+Math.sign(x-a[i]);return Math.abs(x-a[i]);});}
 return [S,R,s];
}
const [A,B]=W.map(read);
const moment=(S,k)=>S.reduce((a,x)=>a+BigInt(x)**BigInt(k),0n);
if(A[2]!==B[2]||String([A[1].at(-1),B[1].at(-1)])!=="52,22")throw Error("fold");
for(let k=1;k<=5;k++)if(moment(A[0],k)!==moment(B[0],k))throw Error("moment");
const d=A[1].map((x,j)=>BigInt(x-B[1][j])).reverse();
const C=(x,k)=>{let v=1n;for(let j=1n;j<=k;j++)v=v*(x-j+1n)/j;return v;};
let q=Array.from({length:8},(_,i)=>d.reduce((s,x,j)=>s+x*C(BigInt(i+j-1),BigInt(j)),0n)),v=[];
while(q.length){v.push(q[0]);q=q.slice(1).map((x,i)=>x-q[i]);}
if(String(v)!=="30,1,33,59,84,65,25,3")throw Error(v);
```
