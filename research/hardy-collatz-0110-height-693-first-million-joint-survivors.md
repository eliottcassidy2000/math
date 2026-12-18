# The first million joint 6.93m survivors all fail on their literal trajectories

In the least-gap 0110 target-adjacency chart, keep the same two named seeds
m=25339+24576t, p=2m−5461. If a cycle stays strictly below 6.93m at every odd site, it must survive the [joint depth-38 binary / depth-27 ternary bank](https://github.com/eliottcassidy2000/math/blob/b2baa125dd42371cabc338eb5d8ec5473478fb2a/research/riemann-collatz-0110-height-693-joint-depth27.md). That bank leaves 188,107,920 classes on a joint period. This note changes the quantifier: it processes **actual parameter addresses in increasing order**, not a density of classes.

The first **1,000,000** joint survivors all fail on their literal paired forward paths within **81 shortcut steps**. Of these, 621,315 descend below m first, and 378,685 first exceed or attain 6.93m at an odd site. The largest shortcut counts in the two cases are 81 and 78. The first joint survivor t=2,395,887,400,864,768 is ruled out by descent at step 55: the second probe moves from 109,021,083,106,645,961,228 to 54,510,541,553,322,980,614, below m=58,881,328,763,652,563,707.

Together with the [small-parameter forward check](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md), this yields the pointwise necessary condition for any such hypothetical cycle:
```
t >= 11139639264154324323328,
m >= 273767774555856674570134267.
```
The bound is the **next address of the joint bank**, not a witness for a cycle and not an asserted optimal stopping threshold.

## Ordering, not Cartesian expansion

The 1,540 forward residues f give disjoint streams of t=f+2^38 k. As in the joint source, use one sorted list of rotated ternary residues to find the next admissible k in any stream by a circular binary search. Start with the first entry of each stream in a min-heap. Take the heap minimum, read its two literal orbits, and advance exactly that stream. The heap invariant proves there is no skipped address below the next minimum. After building the original banks, the literal pass uses O(1540) additional memory and O(log(1540)+log(122148)) overhead per candidate. All orbit steps and cap checks use exact integers. An even site below the minimum excludes the chart, but an even high site does not.

This is another distinction between the [144/1440 archive receipts](https://github.com/eliottcassidy2000/math/blob/9c2bd54bda65a6b748e81ac2877dbdd14e8dc2f0/research/hardy-collatz-144-1440-fifth-split-rank-fence.md) and a named physical read: CRT restores candidate addresses, not their literal continuation. Nothing here rules out taller cycles, addresses above the bound, or cycles outside the chart.

## Exact replay

Run the complete JavaScript block from the pinned [joint depth-27 source](https://github.com/eliottcassidy2000/math/blob/b2baa125dd42371cabc338eb5d8ec5473478fb2a/research/riemann-collatz-0110-height-693-joint-depth27.md), then append:

```js
const H=1440,M=693n,D=100n;
function step(z){return z&1n?(3n*z+1n)/2n:z/2n;}
function screen(t){const m=25339n+24576n*t,p=2n*m-5461n;let a=m,b=p;
 for(let i=0;i<=H;i++){
  if(a<m||b<m)return [i,0,String(a),String(b)];
  if(((a&1n)&&D*a>=M*m)||((b&1n)&&D*b>=M*m))return [i,1,String(a),String(b)];
  a=step(a);b=step(b);
 }
 return [H+1,-1,String(a),String(b)];
}
const heap=[];
function push(x){let j=heap.length;heap.push(x);while(j){let i=(j-1)>>1;if(heap[i][0]<=x[0])break;heap[j]=heap[i];j=i;}heap[j]=x;}
function pop(){const r=heap[0],x=heap.pop();if(heap.length){let j=0;while(2*j+1<heap.length){let i=2*j+1;if(i+1<heap.length&&heap[i+1][0]<heap[i][0])i++;if(heap[i][0]>=x[0])break;heap[j]=heap[i];j=i;}heap[j]=x;}return r;}
function successor(f,T){const k0=T<=f?0n:(T-f+P-1n)/P,v=(f*I+k0)%Q;return f+P*(k0+next(v)-v);}
for(const row of A.leaves){const f=BigInt(row[0]);push([successor(f,1n<<24n),f]);}
const reports=[], stats=[0,0,0],max=[0,0];let bound=0n;
for(let i=0;i<1000000;i++){
 const [t,f]=pop(),z=screen(t);stats[z[1]+1]++;
 if(z[1]<0){reports.push([i,String(t),z]);break;}
 if(z[0]>max[z[1]])max[z[1]]=z[0];bound=t;
 push([successor(f,t+1n),f]);
 if([0,1439,9999,49999,999999].includes(i))reports.push([i+1,String(t),String(heap[0][0]),z[0],z[1]]);
}
if(stats.join()!=="0,621315,378685"||max.join()!=="81,78"||
 String(bound)!=="11139636291484053720064"||String(heap[0][0])!=="11139639264154324323328")throw Error(JSON.stringify(reports));
console.log({reports,stats,max,bound:String(bound)});
```

## The stronger 60-by-30 bank, ordered in the same way

On the [60-bit / 30-step primitive bank](https://github.com/eliottcassidy2000/math/blob/13743d3d31546b245615ffcca082e70dca8f7570/research/collatz-0110-plateau-60-by-30-primitive-joint-fence.md), the first **144,000** joint survivors all fail within **105 shortcut steps**. Descent accounts for 91,249 and a high odd site for 52,751. In particular its former first survivor 3,943,037,742,174,075,513,856 descends at step 79.

The next allowed address of that finite bank is **t = 611060352707784658520624128**, corresponding to **m = 15017419228146515767802858595067**. All smaller parameters are now excluded in this chart at the specified cap. This does not decide whether the next address also fails. For the stronger replay, take only the definitions of exact and reverse from the pinned depth-27 source, stop before its const A=exact, and append the full code below. Expected stats are [0,91249,52751], longest [105,103], last checked 611055008334153407362026496, and next 611060352707784658520624128.

```js
const A=exact(60,693n,100n,1n<<24n,20_000_000), back=reverse(30,693n,100n,1_400_000);
if(A.exceed||A.leaves.length!==173569||A.leaves.some(x=>x[2]!=="0"||x[3]!==null)||back.amb||back.R.length!==321554)throw Error("banks");
const P=2n**60n,Q=3n**30n,turn=P*Q;
function inv(a,b){let c=1n,d=0n,m=b;while(b){const q=a/b;[a,b]=[b,a-q*b];[c,d]=[d,c-q*d];}return(c%m+m)%m;}
const I=inv(P,Q), G=back.R.map(x=>x[4]*I%Q).sort((x,y)=>x<y?-1:x>y?1:0);
function next(x){let a=0,b=G.length;while(a<b){let c=(a+b)>>1;if(G[c]<x)a=c+1;else b=c;}return a<G.length?G[a]:G[0]+Q;}
const H=1440,M=693n,D=100n;
function step(z){return z&1n?(3n*z+1n)/2n:z/2n;}
function screen(t){const m=25339n+24576n*t,p=2n*m-5461n;let a=m,b=p;
 for(let i=0;i<=H;i++){
  if(a<m||b<m)return [i,0,String(a),String(b)];
  if(((a&1n)&&D*a>=M*m)||((b&1n)&&D*b>=M*m))return [i,1,String(a),String(b)];
  a=step(a);b=step(b);
 }
 return [H+1,-1,String(a),String(b)];
}
const heap=[];
function push(x){let j=heap.length;heap.push(x);while(j){let i=(j-1)>>1;if(heap[i][0]<=x[0])break;heap[j]=heap[i];j=i;}heap[j]=x;}
function pop(){const r=heap[0],x=heap.pop();if(heap.length){let j=0;while(2*j+1<heap.length){let i=2*j+1;if(i+1<heap.length&&heap[i+1][0]<heap[i][0])i++;if(heap[i][0]>=x[0])break;heap[j]=heap[i];j=i;}heap[j]=x;}return r;}
function successor(f,T){const k0=T<=f?0n:(T-f+P-1n)/P,v=(f*I+k0)%Q;return f+P*(k0+next(v)-v);}
for(const row of A.leaves){const f=BigInt(row[0]);push([successor(f,1n<<24n),f]);}
const reports=[], stats=[0,0,0],max=[0,0];let bound=0n;
for(let i=0;i<144000;i++){
 const [t,f]=pop(),z=screen(t);stats[z[1]+1]++;
 if(z[1]<0){reports.push([i,String(t),z]);break;}
 if(z[0]>max[z[1]])max[z[1]]=z[0];bound=t;
 push([successor(f,t+1n),f]);
 if([0,1439,9999,49999,143999].includes(i))reports.push([i+1,String(t),String(heap[0][0]),z[0],z[1]]);
}
if(stats.join()!=="0,91249,52751"||max.join()!=="105,103"||String(bound)!=="611055008334153407362026496"||String(heap[0][0])!=="611060352707784658520624128")throw Error(JSON.stringify(reports));
```
